"""list_pride_files lists every file of a PRIDE project, over MCP and the CLI, with clear errors (#201)."""

from __future__ import annotations

import asyncio
import io
import json
import re
from pathlib import Path
from urllib.error import HTTPError, URLError

import pytest

from proteomics_mcp.cli import main as cli_main
from proteomics_mcp.core import pride_files, sdrf

ROOT = Path(__file__).resolve().parents[1]


def _record(index: int) -> dict:
    raw = index % 5 == 0
    name = f"run_{index:03d}.raw" if raw else f"result_{index:03d}.tsv"
    return {
        "fileName": name,
        "fileSizeBytes": 1000 + index,
        "fileCategory": {"value": "RAW" if raw else "SEARCH", "name": "Associated raw file URI" if raw else "Search engine output file URI"},
        "publicFileLocations": [{"name": "FTP Protocol", "value": f"ftp://ftp.pride.ebi.ac.uk/pride/data/archive/2025/01/PXD000250/{name}"}],
    }


@pytest.fixture
def pride(monkeypatch):
    """A PRIDE with PXD000250 (250 files, three pages of at most 100) and no PXD000404."""
    calls = []

    def read(url, timeout_seconds):
        calls.append(url)
        if "/files?" in url:
            accession = re.search(r"/projects/(\w+)/files", url).group(1)
            page = int(re.search(r"page=(\d+)", url).group(1))
            if accession != "PXD000250":
                return []  # PRIDE answers an unknown accession with an empty list
            return [_record(i) for i in range(page * 100, min(250, page * 100 + 100))]
        if url.endswith("/projects/PXD000404"):
            raise HTTPError(url, 404, "Not Found", {}, io.BytesIO(b"The project accession is not in the database"))
        return {"accession": url.rsplit("/", 1)[-1]}

    monkeypatch.setattr(sdrf, "_read_json_url", read)
    monkeypatch.setattr(pride_files, "_read_json_url", read)
    return calls


def test_more_than_100_files_are_listed_completely(pride):
    result = pride_files.list_pride_files("PXD000250", limit=0)
    assert result["total_files"] == result["matching_files"] == result["returned_files"] == 250
    assert not result["truncated"]
    assert sum(1 for url in pride if "/files?" in url) == 3
    assert result["categories"] == {"RAW": 50, "SEARCH": 200}


def test_the_default_limit_bounds_the_output_but_counts_everything(pride):
    result = pride_files.list_pride_files("pxd000250")
    assert (result["total_files"], result["matching_files"], result["returned_files"], result["truncated"]) == (250, 250, 200, True)
    first = result["files"][0]
    assert first == {"file_name": "result_001.tsv", "category": "SEARCH", "category_name": "Search engine output file URI",
                     "size_bytes": 1001, "download_url": "https://ftp.pride.ebi.ac.uk/pride/data/archive/2025/01/PXD000250/result_001.tsv"}


@pytest.mark.parametrize(("arguments", "matching"), [({"category": "raw"}, 50), ({"category": "Associated raw file URI"}, 50),
                                                     ({"name_pattern": "*.RAW"}, 50), ({"name_pattern": "result_00?.tsv"}, 8),
                                                     ({"category": "SEARCH", "name_pattern": "*_1*"}, 80)])
def test_filters(pride, arguments, matching):
    result = pride_files.list_pride_files("PXD000250", limit=0, **arguments)
    assert result["matching_files"] == result["returned_files"] == matching
    assert result["total_files"] == 250


def test_unknown_accession_and_bad_input(pride):
    with pytest.raises(LookupError, match="PRIDE has no project PXD000404"):
        pride_files.list_pride_files("PXD000404")
    with pytest.raises(ValueError, match="'project_accession' must be a PRIDE accession"):
        pride_files.list_pride_files("PXD12")
    with pytest.raises(ValueError, match="'limit' must be 0 or more"):
        pride_files.list_pride_files("PXD000250", limit=-1)


def test_pride_unreachable(monkeypatch):
    def offline(url, timeout_seconds):
        raise URLError("nodename nor servname provided")

    monkeypatch.setattr(sdrf, "_read_json_url", offline)
    with pytest.raises(ConnectionError, match="Could not reach PRIDE while listing files for PXD000250"):
        pride_files.list_pride_files("PXD000250")


def test_cli(pride, capsys):
    cli_main(["list-pride-files", "--project-accession", "PXD000250", "--category", "RAW", "--limit", "5"])
    result = json.loads(capsys.readouterr().out)
    assert (result["matching_files"], result["returned_files"], result["truncated"]) == (50, 5, True)
    assert all(f["file_name"].endswith(".raw") for f in result["files"])


def _call_tool(name: str, arguments: dict):
    from mcp import Client

    from proteomics_mcp.server import mcp

    async def call():
        async with Client(mcp) as client:
            return await client.call_tool(name, arguments)

    return asyncio.run(call())


def test_mcp(pride, monkeypatch):
    pytest.importorskip("mcp")
    ok = _call_tool("list_pride_files", {"project_accession": "PXD000250", "name_pattern": "*.raw", "limit": 0})
    assert not ok.is_error
    assert json.loads(ok.content[0].text)["returned_files"] == 50
    unknown = _call_tool("list_pride_files", {"project_accession": "PXD000404"})
    assert unknown.is_error and "LookupError: PRIDE has no project PXD000404" in unknown.content[0].text

    def offline(url, timeout_seconds):
        raise URLError("nodename nor servname provided")

    monkeypatch.setattr(sdrf, "_read_json_url", offline)
    unreachable = _call_tool("list_pride_files", {"project_accession": "PXD000250"})
    assert unreachable.is_error and "ConnectionError: Could not reach PRIDE" in unreachable.content[0].text


def test_manifest_reference_and_privacy_mention_it():
    manifest = json.loads((ROOT / "manifest.json").read_text(encoding="utf-8"))
    assert "list_pride_files" in {tool["name"] for tool in manifest["tools"]}
    assert "list_pride_files" in (ROOT / "docs" / "reference.md").read_text(encoding="utf-8")
    assert "list_pride_files" in (ROOT / "PRIVACY.md").read_text(encoding="utf-8")
