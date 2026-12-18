"""Batch 1, item 4 of #30: PRIDE USI spectra vs the stored reference payloads.

Step a compares observed peaks (data source); step b compares metrics, and only where
the peaks match. Peak differences are data-source differences, not bugs.
"""

from __future__ import annotations

import csv
import json
import math
import re
from importlib.metadata import version
from pathlib import Path

import pytest
from packaging.version import Version

pytestmark = [pytest.mark.e2e, pytest.mark.network, pytest.mark.external("PRIDE")]

INSTALLED = Version(version("proteomics-mcp"))

# examples/ folder -> dataset key in the Zenodo raw_file_inventory.tsv
EXAMPLE_DATASETS = {
    "17_maxquant_top5": "tum",
    "18_fragpipe_top5": "arabidopsis",
    "19_proteome_discoverer_top5": "sbrodae",
    "22_hela_instanovo_top5": "hela",
    "23_sbrodae_casanovo_top5": "sbrodae",
}
MZ_TOLERANCE = 1e-4  # Da
INTENSITY_RTOL = 1e-4  # relative
METRIC_ATOL = 1e-6  # absolute; MS2PIP 4.2.0 vs 4.1.2 differs by < 1e-7 for 3+ precursors (#23)
METRICS = ("spectral_angle", "cosine_similarity", "pearson_correlation", "explained_intensity_fraction")
REPO_EXAMPLES = Path(__file__).resolve().parents[2] / "examples"


def _payload_cases() -> list[tuple[str, Path]]:
    cases = []
    for folder in sorted(EXAMPLE_DATASETS):
        cases += [(folder, path) for path in sorted((REPO_EXAMPLES / folder).glob("*_payload.json"))]
    return cases


CASES = _payload_cases()


def _usi(zenodo: Path, folder: str, payload: dict) -> str:
    inventory = {row["dataset"]: row for row in csv.DictReader((zenodo / "raw_file_inventory.tsv").open(), delimiter="\t")}
    row = inventory[EXAMPLE_DATASETS[folder]]
    stem = row["pride_raw_filename"].removesuffix(".raw")
    return f"mzspec:{row['pride_accession']}:{stem}:scan:{payload['observed']['scan_number']}"


def ms_level(spectrum: dict) -> int | None:
    """The MS level PRIDE states for a retrieved spectrum (PROXI attribute MS:1000511), or None when it states none."""
    for attr in (spectrum.get("metadata") or {}).get("attributes") or []:
        if attr.get("accession") == "MS:1000511" or str(attr.get("name", "")).lower() == "ms level":
            try:
                return int(attr.get("value"))
            except (TypeError, ValueError):
                return None
    return None


def served_wrong_spectrum(spectrum: dict) -> bool:
    """PRIDE sent a spectrum that is not MS2 for a USI of an MS2 reference payload (the S. brodae run since 30 Nov, #211)."""
    level = ms_level(spectrum)
    return level is not None and level != 2


# From the release with #211 on, the tool refuses such a spectrum itself: "USI ...: pride returned an MS1 spectrum ..."
REFUSED_WRONG_LEVEL = re.compile(r"returned an MS(?!2 )\d+ spectrum")


def check_retrieval(outside, usi: str, is_error: bool, spectrum) -> None:
    """Skip as external when PRIDE failed for this USI or served a spectrum of the wrong MS level."""
    outside.check("PRIDE", f"retrieve_usi_spectrum {usi}", is_error, spectrum)
    if is_error and REFUSED_WRONG_LEVEL.search(str(spectrum)):
        outside.skip("PRIDE", f"retrieve_usi_spectrum {usi}", spectrum)
    if not is_error and served_wrong_spectrum(spectrum):
        outside.skip("PRIDE", f"retrieve_usi_spectrum {usi}", f"PRIDE served an MS{ms_level(spectrum)} spectrum for an MS2 scan")


def compare_peaks(reference: dict, retrieved: dict) -> dict:
    """Match peaks by m/z within MZ_TOLERANCE; report counts and intensity agreement."""
    ref = sorted(zip(reference["mz"], reference["intensity"]))
    got = sorted(zip(retrieved["mz"], retrieved["intensity"]))
    matched, unmatched_ref, i = [], [], 0
    used = set()
    for mz, intensity in ref:
        while i < len(got) and got[i][0] < mz - MZ_TOLERANCE:
            i += 1
        j = i
        hit = None
        while j < len(got) and got[j][0] <= mz + MZ_TOLERANCE:
            if j not in used:
                hit = j
                break
            j += 1
        if hit is None:
            unmatched_ref.append(mz)
        else:
            used.add(hit)
            matched.append((intensity, got[hit][1]))
    intensity_ok = all(math.isclose(a, b, rel_tol=INTENSITY_RTOL) for a, b in matched)
    return {
        "reference_peaks": len(ref), "retrieved_peaks": len(got), "matched": len(matched),
        "missing_in_usi": len(unmatched_ref), "extra_in_usi": len(got) - len(used),
        "intensities_within_rtol": intensity_ok,
        "identical": len(matched) == len(ref) == len(got) and intensity_ok,
        "precursor_mz": [reference.get("precursor_mz"), retrieved.get("precursor_mz")],
        "precursor_charge": [reference.get("precursor_charge"), retrieved.get("precursor_charge")],
    }


def _score(tool, payload: dict, observed: dict, predicted: dict | None, config_path: Path) -> dict:
    settings = payload["metrics"]["annotation_settings"]
    arguments = {
        "candidate": payload["metrics"]["candidate"], "observed": observed,
        "tolerance": settings["tolerance"], "tolerance_unit": settings["tolerance_unit"],
        "annotation_ion_types": settings["annotation_ion_types"], "annotation_max_isotope": settings["annotation_max_isotope"],
        "annotation_max_ion_charge": settings["annotation_max_ion_charge"],
        "annotation_neutral_losses": settings["annotation_neutral_losses"],
        "config_path": str(config_path),
    }
    if predicted is not None:
        arguments["predicted"] = predicted
    else:
        arguments.update({"predictor_backend": "ms2pip", "ms2pip_model": payload["predicted"]["metadata"]["requested_model"]})
    is_error, result = tool("score_spectrum", arguments)
    assert not is_error, result
    return result


@pytest.fixture(scope="module")
def retrieved(zenodo, tool):
    """Retrieve each USI once per module."""
    cache = {}
    for folder, path in CASES:
        payload = json.loads(path.read_text())
        usi = _usi(zenodo, folder, payload)
        cache[path.name] = (usi, tool("retrieve_usi_spectrum", {"usi": usi, "timeout_seconds": 60}))
    return cache


@pytest.mark.parametrize(("folder", "path"), CASES, ids=[p.name.removesuffix("_payload.json") for _, p in CASES])
def test_usi_peaks_vs_payload(retrieved, report, outside, folder, path):
    """Step a: observed peaks from PRIDE vs the payload (data-source comparison)."""
    payload = json.loads(path.read_text())
    usi, (is_error, spectrum) = retrieved[path.name]
    check_retrieval(outside, usi, is_error, spectrum)
    if is_error:
        report("usi", f"step a {path.name}", "fail", {"usi": usi, "error": spectrum})
        pytest.fail(f"retrieve_usi_spectrum failed for {usi}: {spectrum}")
    comparison = compare_peaks(payload["observed"], spectrum)
    report("usi", f"step a {path.name}", "identical" if comparison["identical"] else "differs", {"usi": usi, **comparison})


@pytest.mark.xfail(INSTALLED < Version("0.1.10"), strict=True,
                   reason="#41 (fixed in 0.1.10): the PRIDE precursor m/z (MS:1000744 / MS:1000827) is not parsed")
def test_usi_spectra_carry_precursor_mz(retrieved, report, outside):
    wrong = [usi for usi, (is_error, spectrum) in retrieved.values() if not is_error and served_wrong_spectrum(spectrum)]
    missing = [usi for usi, (is_error, spectrum) in retrieved.values()
               if not is_error and usi not in wrong and spectrum.get("precursor_mz") is None]
    report("usi", "precursor_mz present in USI spectra", "fail (#41)" if missing else "pass",
           {"missing": len(missing), "not_ms2_at_pride": len(wrong), "of": len(retrieved)})
    assert not missing, f"{len(missing)} of {len(retrieved)} USI spectra have no precursor_mz"
    if wrong:
        outside.skip("PRIDE", "precursor_mz present in USI spectra", f"{len(wrong)} of {len(retrieved)} USIs returned a spectrum that is not MS2: {wrong[:3]}")


@pytest.mark.xfail(INSTALLED < Version("0.2.0"), strict=True, reason="#135 (fixed in 0.2.0): USI spectra have no rt_seconds")
def test_usi_spectra_carry_the_retention_time_of_the_reference(retrieved, report, outside):
    """PRIDE's scan start time, read as seconds, equals the retention time the mzML gave the reference payload (#135)."""
    differences, missing, wrong = {}, [], []
    for name, (usi, (is_error, spectrum)) in retrieved.items():
        if is_error:
            continue
        if served_wrong_spectrum(spectrum):
            wrong.append(usi)
            continue
        reference = json.loads(next(REPO_EXAMPLES.glob(f"*/{name}")).read_text())["observed"].get("rt_seconds")
        if spectrum.get("rt_seconds") is None:
            missing.append(usi)
        elif reference is not None:
            differences[usi] = abs(spectrum["rt_seconds"] - reference)
    worst = max(differences.values(), default=None)
    status = "pass" if not missing and worst is not None and worst < 0.01 else "fail (#135)"
    report("usi", "rt_seconds present and equal to the reference", status, {"missing": len(missing), "max_abs_delta_s": worst})
    assert not missing, f"{len(missing)} of {len(retrieved)} USI spectra have no rt_seconds"
    assert worst is not None and worst < 0.01, worst
    if wrong:
        outside.skip("PRIDE", "rt_seconds of USI spectra", f"{len(wrong)} of {len(retrieved)} USIs returned a spectrum that is not MS2: {wrong[:3]}")


@pytest.mark.parametrize(("folder", "path"), CASES, ids=[p.name.removesuffix("_payload.json") for _, p in CASES])
def test_usi_metrics_with_stored_prediction(retrieved, tool, report, outside, metric_config, folder, path):
    """Step b (scoring engine): only where peaks match; predictions taken from the payload."""
    payload = json.loads(path.read_text())
    usi, (is_error, spectrum) = retrieved[path.name]
    check_retrieval(outside, usi, is_error, spectrum)
    if is_error or not compare_peaks(payload["observed"], spectrum)["identical"]:
        pytest.skip("peaks differ from the reference payload (data source); metrics not compared")
    result = _score(tool, payload, spectrum, payload["predicted"], metric_config(payload))
    deltas = {name: abs(result[name] - payload["metrics"][name]) for name in METRICS}
    status = "pass" if max(deltas.values()) <= METRIC_ATOL else "fail"
    report("usi", f"step b stored prediction {path.name}", status, {"usi": usi, "max_abs_delta": deltas})
    assert status == "pass", deltas


@pytest.mark.usefixtures("ms2pip_runtime")
@pytest.mark.parametrize(("folder", "path"), CASES, ids=[p.name.removesuffix("_payload.json") for _, p in CASES])
def test_usi_metrics_with_live_ms2pip(retrieved, tool, report, outside, metric_config, folder, path):
    """Step b (live MS2PIP 4.2.0 in 0.1.9): only where peaks match."""
    payload = json.loads(path.read_text())
    usi, (is_error, spectrum) = retrieved[path.name]
    check_retrieval(outside, usi, is_error, spectrum)
    if is_error or not compare_peaks(payload["observed"], spectrum)["identical"]:
        pytest.skip("peaks differ from the reference payload (data source); metrics not compared")
    result = _score(tool, payload, spectrum, None, metric_config(payload))
    deltas = {name: abs(result[name] - payload["metrics"][name]) for name in METRICS}
    status = "pass" if max(deltas.values()) <= METRIC_ATOL else "fail"
    report("usi", f"step b live MS2PIP {path.name}", status, {"usi": usi, "charge": payload["predicted"]["precursor_charge"],
                                                               "max_abs_delta": deltas})
    assert status == "pass", deltas
