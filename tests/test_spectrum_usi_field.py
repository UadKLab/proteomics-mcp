"""The "Spectrum USI" field of the metadata panel shows a USI, and a value that is not a USI is labelled "Spectrum ID"
(#199)."""

from __future__ import annotations

import copy
import json
import re
from pathlib import Path

import pytest

from proteomics_mcp.core.visualization import render_spectrum_comparison_html

ROOT = Path(__file__).resolve().parents[1]
PAYLOADS = sorted((ROOT / "examples").glob("*/*_payload.json"))
FIGURE2 = ROOT / "examples" / "22_hela_instanovo_top5" / "rank_2_scan_11648_EFHLNESGDPSSK_payload.json"
USI = "mzspec:PXD044934:20230606_MK_E1200_MVL_FAIMS_2CV_15cm_70min_0000_DDA_200ng_QC1_Hela_QC:scan:11648"


def _labelled(payload: dict, tmp_path: Path) -> dict[str, str]:
    html = render_spectrum_comparison_html(payload, tmp_path / "view.html")
    found = {}
    for label in ("Spectrum USI", "Spectrum ID"):
        match = re.search(rf"{label}</[^>]+>\s*<[^>]+>([^<]*)<", html)
        if match:
            found[label] = match.group(1)
    return found


def test_a_spectrum_retrieved_by_usi_shows_its_usi_whatever_the_candidate_id(tmp_path):
    payload = copy.deepcopy(json.loads(FIGURE2.read_text(encoding="utf-8")))
    payload["observed"]["spectrum_id"] = USI  # as retrieve_usi_spectrum returns it
    payload["observed"]["metadata"] = {**(payload["observed"].get("metadata") or {}), "usi": USI}
    payload["metrics"]["candidate"]["spectrum_id"] = "11648"  # the table's own ID
    payload["metrics"]["candidate"].pop("usi", None)
    assert _labelled(payload, tmp_path) == {"Spectrum USI": USI}  # on main: "Spectrum USI": "11648"


def test_the_candidates_usi_is_shown(tmp_path):
    payload = copy.deepcopy(json.loads(FIGURE2.read_text(encoding="utf-8")))
    payload["metrics"]["candidate"]["usi"] = USI
    payload["metrics"]["candidate"]["spectrum_id"] = "11648"
    assert _labelled(payload, tmp_path) == {"Spectrum USI": USI}


def test_a_value_that_is_not_a_usi_is_labelled_spectrum_id(tmp_path):
    payload = copy.deepcopy(json.loads(FIGURE2.read_text(encoding="utf-8")))
    payload["metrics"]["candidate"]["spectrum_id"] = "11648"
    payload["metrics"]["candidate"].pop("usi", None)
    payload["observed"]["spectrum_id"] = "controllerType=0 controllerNumber=1 scan=11648"
    payload["observed"]["metadata"] = {}
    assert _labelled(payload, tmp_path) == {"Spectrum ID": "11648"}  # on main: labelled "Spectrum USI"


@pytest.mark.parametrize("path", PAYLOADS, ids=[p.parent.name + "/" + p.name[:24] for p in PAYLOADS])
def test_no_example_labels_a_non_usi_as_usi(path, tmp_path):
    shown = _labelled(json.loads(path.read_text(encoding="utf-8")), tmp_path)
    assert len(shown) == 1
    if "Spectrum USI" in shown:
        assert shown["Spectrum USI"].startswith("mzspec:")
