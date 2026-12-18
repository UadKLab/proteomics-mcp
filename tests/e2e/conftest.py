"""Shared fixtures for end-to-end checks of the installed package (#30).

Run with the interpreter of an environment where proteomics-mcp was installed from
PyPI (never from this source tree):

    python -m pytest -o pythonpath= -m e2e tests/e2e

Environment variables:
    PROTEOMICS_MCP_E2E_CACHE   download cache (default: ~/.cache/proteomics-mcp-e2e)
    PROTEOMICS_MCP_E2E_REPORT  write a JSON report of all recorded checks to this path
    PROTEOMICS_MCP_E2E_BRUKER  set to 1 to download and convert the 522 MB timsTOF run (batch 3)
"""

from __future__ import annotations

import asyncio
import hashlib
import http.client
import json
import os
import re
import shutil
import subprocess
import sys
import urllib.error
import urllib.parse
import urllib.request
import zipfile
from importlib.metadata import version
from pathlib import Path
from typing import Any, NoReturn

import pytest

REPO_ROOT = Path(__file__).resolve().parents[2]
EXAMPLES_DIR = REPO_ROOT / "examples"

ZENODO_RECORD = "23295902"
ZENODO_URL = f"https://zenodo.org/records/{ZENODO_RECORD}/files/supplement.zip?download=1"
ZENODO_MD5 = "1445e7af348b12c703f477d50fb01130"

_RECORDS: list[dict[str, Any]] = []


def _package_location() -> Path:
    import proteomics_mcp

    return Path(proteomics_mcp.__file__).resolve().parent


@pytest.fixture(scope="session", autouse=True)
def installed_package() -> dict[str, str]:
    """End-to-end checks must exercise the installed package, not the source tree."""
    location = _package_location()
    if "site-packages" not in location.parts:
        pytest.exit(f"e2e tests require an installed proteomics-mcp; imported from {location}", returncode=4)
    info = {"proteomics-mcp": version("proteomics-mcp"), "mcp": version("mcp"), "ms2pip": version("ms2pip"),
            "python": sys.version.split()[0], "platform": sys.platform, "location": str(location)}
    record("environment", "installed package", "info", info)
    return info


def record(section: str, item: str, status: str, details: dict[str, Any] | None = None) -> None:
    """Collect a result line for the per-batch report posted on #30."""
    _RECORDS.append({"section": section, "item": item, "status": status, "details": details or {}})


def pytest_sessionfinish(session, exitstatus):
    report = os.environ.get("PROTEOMICS_MCP_E2E_REPORT")
    if report and _RECORDS:
        Path(report).write_text(json.dumps(_RECORDS, indent=1, default=str), encoding="utf-8")


def _cache_dir() -> Path:
    root = Path(os.environ.get("PROTEOMICS_MCP_E2E_CACHE", Path.home() / ".cache" / "proteomics-mcp-e2e"))
    root.mkdir(parents=True, exist_ok=True)
    return root


def _md5(path: Path) -> str:
    digest = hashlib.md5()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _fetch_verified(url: str, target: Path, service: str, digest, expected: str, *, timeout: int, attempts: int = 2) -> None:
    """Download url to target and check its digest; a failed or corrupted download is tried again, then reported as external.

    A 404 is not an outage: it means the URL in these tests is wrong, so it fails the check.
    """
    problem = ""
    for _ in range(attempts):
        partial = target.with_name(target.name + ".part")
        try:
            with urllib.request.urlopen(url, timeout=timeout) as response, partial.open("wb") as handle:
                shutil.copyfileobj(response, handle)
        except urllib.error.HTTPError as exc:
            if exc.code == 404:
                raise
            problem = f"{url}: HTTP Error {exc.code}: {exc.reason}"
            continue
        except (OSError, http.client.HTTPException) as exc:
            problem = f"{url}: {type(exc).__name__}: {exc}"
            continue
        got = digest(partial)
        if got == expected:
            partial.replace(target)
            return
        problem = f"{url}: downloaded file has checksum {got}, expected {expected} (corrupted or changed upstream)"
        partial.unlink(missing_ok=True)
    external(service, target.name, problem)


@pytest.fixture(scope="session")
def zenodo() -> Path:
    """The manuscript's Zenodo supplement, downloaded once, md5-checked and extracted."""
    archive = _cache_dir() / f"zenodo-{ZENODO_RECORD}-supplement.zip"
    if not archive.is_file() or _md5(archive) != ZENODO_MD5:
        _fetch_verified(ZENODO_URL, archive, "Zenodo", _md5, ZENODO_MD5, timeout=300)
    checksum = _md5(archive)
    target = _cache_dir() / f"zenodo-{ZENODO_RECORD}"
    if not (target / "supplement" / "raw_file_inventory.tsv").is_file():
        with zipfile.ZipFile(archive) as bundle:
            members = [m for m in bundle.namelist() if not m.startswith("__MACOSX/") and not m.endswith(".DS_Store")]
            bundle.extractall(target, members=members)
    record("inputs", "Zenodo supplement.zip", "info", {"record": ZENODO_RECORD, "md5": checksum,
                                                         "sha256": hashlib.sha256(archive.read_bytes()).hexdigest()})
    return target / "supplement"


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def download(url: str, name: str, sha256: str) -> Path:
    """Download a public input once into the cache and verify its sha256."""
    target = _cache_dir() / name
    if not target.is_file() or _sha256(target) != sha256:
        _fetch_verified(url, target, urllib.parse.urlsplit(url).hostname or "download", _sha256, sha256, timeout=600)
    checksum = _sha256(target)
    record("inputs", name, "info", {"url": url, "sha256": checksum, "bytes": target.stat().st_size})
    return target


@pytest.fixture(scope="session")
def fetch():
    return download


@pytest.fixture(scope="session")
def examples_dir() -> Path:
    if not EXAMPLES_DIR.is_dir():
        pytest.skip("examples/ (reference payloads) is only available in a repository checkout")
    return EXAMPLES_DIR


def _structured(result: Any) -> Any:
    content = result.structured_content
    if isinstance(content, dict) and set(content) == {"result"}:
        return content["result"]
    return content


def call_tool(name: str, arguments: dict[str, Any]) -> tuple[bool, Any]:
    """Call an MCP tool of the installed server through the in-memory MCP client.

    Returns (is_error, structured result or error text).
    """
    from mcp import Client

    from proteomics_mcp.server import mcp

    async def _call():
        async with Client(mcp) as client:
            return await client.call_tool(name, arguments)

    result = asyncio.run(_call())
    if result.is_error:
        return True, " ".join(getattr(block, "text", "") for block in result.content)
    return False, _structured(result)


def run_cli(*args: str, timeout: int = 600) -> subprocess.CompletedProcess[str]:
    """Run the installed console script that sits next to the current interpreter."""
    bindir = Path(sys.executable).parent
    script = next((bindir / name for name in ("proteomics-mcp", "proteomics-mcp.exe") if (bindir / name).is_file()), None)
    assert script is not None, f"proteomics-mcp console script not found in {bindir}"
    return subprocess.run([str(script), *args], capture_output=True, text=True, timeout=timeout)


@pytest.fixture(scope="session")
def tool():
    return call_tool


@pytest.fixture(scope="session")
def cli():
    return run_cli


@pytest.fixture(scope="session")
def report():
    return record


@pytest.fixture(scope="session")
def metric_config(tmp_path_factory):
    """Config that selects the metric profile a reference payload was scored with, read from the payload (#210).

    The payloads under examples/ carry v2 since #192; payloads without a metric_profile were scored by 0.1.x with legacy_v1 (#72).
    """
    root = tmp_path_factory.mktemp("config")

    def _config(payload: dict) -> Path:
        profile = payload["metrics"].get("metric_profile") or "legacy_v1"
        path = root / f"metrics_{profile}.json"
        if not path.is_file():
            path.write_text(json.dumps({"metric_profile": profile}))
        return path

    return _config


# --- outside services ------------------------------------------------------------------------------------------------
# PRIDE, Koina, Zenodo and the other download hosts fail now and then (HTTP 5xx/403, timeouts, refused connections,
# truncated downloads) or start serving different data. Such failures are reported as skips that start with "EXTERNAL",
# and counted in the report and the terminal summary, so a failing run points at our code (#210).

_EXTERNAL_ERROR = re.compile(
    r"HTTP Error (?:403|408|425|429|5\d\d)|\b(?:Bad Gateway|Service Unavailable|Gateway Time-?out|Internal Server Error)\b"
    r"|timed out|TimeoutError|Connection(?:Refused|Reset|Aborted)?Error|Connection (?:refused|reset|aborted)"
    r"|RemoteDisconnected|IncompleteRead|Temporary failure in name resolution|Name or service not known|nodename nor servname"
    r"|getaddrinfo failed|Max retries exceeded|SSLError|UNEXPECTED_EOF|EOF occurred in violation of protocol"
    # Windows words timeouts, refused and dropped connections as Winsock errors (10053, 10054, 10060, 10061).
    r"|WinError 100(?:53|54|60|61)\b|did not properly respond after a period of time|actively refused it",
    re.IGNORECASE,
)
_EXTERNAL: list[tuple[str, str]] = []


def is_external_error(message: object) -> bool:
    """Whether an error message describes an outage of an outside service rather than a failure of proteomics-mcp."""
    return bool(_EXTERNAL_ERROR.search(str(message)))


def external(service: str, item: str, detail: object) -> NoReturn:
    """Report an outside-service problem and skip the check: it says nothing about proteomics-mcp."""
    text = " ".join(str(detail).split())[:400]
    _EXTERNAL.append((service, item))
    record("external", f"{service}: {item}", "external", {"service": service, "detail": text})
    pytest.skip(f"EXTERNAL ({service}) {item}: {text}")


def skip_if_external(service: str, item: str, is_error: bool, result: object) -> None:
    """Skip as external when a tool call failed because of the outside service it calls."""
    if is_error and is_external_error(result):
        external(service, item, result)


def pytest_terminal_summary(terminalreporter):
    if _EXTERNAL:
        counts: dict[str, int] = {}
        for service, _ in _EXTERNAL:
            counts[service] = counts.get(service, 0) + 1
        terminalreporter.write_sep("=", "external services")
        terminalreporter.write_line("Skipped because an outside service failed or changed its data (not a proteomics-mcp failure): "
                                    + ", ".join(f"{service} {n}" for service, n in sorted(counts.items())))


@pytest.fixture(scope="session")
def outside():
    """Helpers for checks that depend on an outside service: outside.check(...) and outside.skip(...)."""
    class _Outside:
        check = staticmethod(skip_if_external)
        skip = staticmethod(external)
        is_error = staticmethod(is_external_error)

    return _Outside
