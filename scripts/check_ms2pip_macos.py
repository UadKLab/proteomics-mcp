#!/usr/bin/env python3
"""Check local MS2PIP scoring on a Mac (#195): the Figure 2 PSM through the CLI and over MCP, with one OpenMP runtime.

Run it with the Python of an environment where proteomics-mcp is installed, with nothing else installed (no Homebrew
libomp needed). From a checkout:

    .venv/bin/python scripts/check_ms2pip_macos.py

On any Apple silicon Mac with uv, without a checkout (installs the given proteomics-mcp into a temporary environment):

    curl -fsSL https://raw.githubusercontent.com/UadKLab/proteomics-mcp/main/scripts/check_ms2pip_macos.py \\
      | uv run --no-project --with "proteomics-mcp @ git+https://github.com/UadKLab/proteomics-mcp@main" python -

It exits with 0 when MS2PIP scores the PSM in both ways with the published values, and 1 otherwise.
"""

from __future__ import annotations

import asyncio
import ctypes
import json
import platform
import re
import subprocess
import sys
import tempfile
import urllib.request
from importlib.metadata import version
from pathlib import Path

PAYLOAD = "examples/22_hela_instanovo_top5/rank_2_scan_11648_EFHLNESGDPSSK_payload.json"
PAYLOAD_URL = f"https://raw.githubusercontent.com/UadKLab/proteomics-mcp/main/{PAYLOAD}"
# Figure 2 at the printed precision; these do not depend on the MS2PIP release (the fragment mass error does, #23)
EXPECTED = {"spectral_angle": (0.834, 3), "cosine_similarity": (0.966, 3), "pearson_correlation": (0.960, 3),
            "matched_ion_count": (18, 0), "total_predicted_ions": (18, 0), "explained_intensity_fraction": (0.471, 3)}


def _payload() -> dict:
    here = Path(__file__).resolve().parents[1] / PAYLOAD if "__file__" in globals() else None
    if here is not None and here.is_file():
        return json.loads(here.read_text(encoding="utf-8"))
    with urllib.request.urlopen(PAYLOAD_URL, timeout=60) as response:
        return json.loads(response.read().decode("utf-8"))


def _console_script() -> str:
    bindir = Path(sys.executable).parent
    for name in ("proteomics-mcp", "proteomics-mcp.exe"):
        if (bindir / name).is_file():
            return str(bindir / name)
    raise SystemExit(f"proteomics-mcp console script not found next to {sys.executable}")


def _mismatches(metrics: dict) -> dict:
    return {k: (metrics.get(k), v) for k, (v, digits) in EXPECTED.items()
            if metrics.get(k) is None or round(metrics[k], digits) != v}


def score_cli(payload: dict, workdir: Path) -> dict:
    (workdir / "candidate.json").write_text(json.dumps(payload["metrics"]["candidate"]))
    (workdir / "spectrum.json").write_text(json.dumps(payload["observed"]))
    completed = subprocess.run([_console_script(), "score-spectrum", "--candidate-json", str(workdir / "candidate.json"),
                                "--spectrum-json", str(workdir / "spectrum.json"), "--predictor-backend", "ms2pip",
                                "--predictor-model", "HCD"], capture_output=True, text=True, timeout=900)
    if completed.returncode != 0:
        return {"error": (completed.stderr or completed.stdout).strip().splitlines()[-1:]}
    return json.loads(completed.stdout)


async def score_mcp(payload: dict) -> dict:
    from mcp import ClientSession, StdioServerParameters
    from mcp.client.stdio import stdio_client

    async with stdio_client(StdioServerParameters(command=_console_script(), args=["serve"])) as (read, write):
        async with ClientSession(read, write) as session:
            await session.initialize()
            result = await session.call_tool("score_spectrum", {
                "candidate": payload["metrics"]["candidate"], "observed": payload["observed"],
                "predictor_backend": "ms2pip", "predictor_model": "HCD"})
            text = " ".join(getattr(block, "text", "") for block in result.content)
            return {"error": text[:400]} if result.is_error else json.loads(text)


def openmp_runtimes_in_process() -> list[str]:
    """Predict here, then list the OpenMP images dyld loaded into this process."""
    from proteomics_mcp.predictors.ms2pip import predict_fragments_ms2pip

    predict_fragments_ms2pip("EFHLNESGDPSSK", 2)
    libc = ctypes.CDLL(None)
    libc._dyld_get_image_name.restype = ctypes.c_char_p
    names = [libc._dyld_get_image_name(i).decode() for i in range(libc._dyld_image_count())]
    return [name for name in names if re.search(r"lib(i?omp|gomp)[^/]*\.dylib$", name)]


def main() -> int:
    if sys.platform != "darwin":
        print("This check is for macOS.")
        return 1
    versions = {name: version(name) for name in ("proteomics-mcp", "ms2pip", "xgboost", "pyopenms")}
    print(f"macOS {platform.mac_ver()[0]} ({platform.machine()}), Python {platform.python_version()}, "
          + ", ".join(f"{k} {v}" for k, v in versions.items()))
    payload = _payload()
    with tempfile.TemporaryDirectory() as tmp:
        results = {"CLI": score_cli(payload, Path(tmp)), "MCP": asyncio.run(score_mcp(payload))}
    ok = True
    for way, metrics in results.items():
        if "error" in metrics:
            print(f"{way}: FAILED: {metrics['error']}")
            ok = False
            continue
        bad = _mismatches(metrics)
        print(f"{way}: spectral angle {metrics['spectral_angle']:.3f}, cosine {metrics['cosine_similarity']:.3f}, "
              f"Pearson {metrics['pearson_correlation']:.3f}, matched {metrics['matched_ion_count']}/"
              f"{metrics['total_predicted_ions']}, fragment error {metrics['fragment_mass_error_abs_mean_ppm']:.3f} ppm"
              + (f"  MISMATCH {bad}" if bad else ""))
        ok = ok and not bad
    runtimes = openmp_runtimes_in_process()
    print(f"OpenMP runtimes in one process: {len(runtimes)}: {runtimes}")
    ok = ok and len(runtimes) == 1
    print("OK" if ok else "FAILED")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
