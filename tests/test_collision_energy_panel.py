"""The metadata panel shows the collision energy used for the prediction and its source; otherwise the spectrum's own,
labelled NCE only when it comes from a Thermo scan filter (#198)."""

from __future__ import annotations

import copy
import json
import re
from pathlib import Path

from proteomics_mcp.core.acquisition import acquisition_metadata_summary
from proteomics_mcp.core.visualization import render_spectrum_comparison_html

ROOT = Path(__file__).resolve().parents[1]
PAYLOAD = ROOT / "examples" / "22_hela_instanovo_top5" / "rank_2_scan_11648_EFHLNESGDPSSK_payload.json"
HEADER = "FTMS + c NSI d Full ms2 723.8262@hcd28.00 [120.0000-1498.2374]"  # the issue's USI spectrum


def _panel_energy(payload: dict, tmp_path: Path) -> str:
    html = render_spectrum_comparison_html(payload, tmp_path / "view.html")
    found = re.search(r"Collision energy</[^>]+>\s*<[^>]+>([^<]*)<", html)
    assert found, "no Collision energy item"
    return found.group(1)


def _usi_like(payload: dict, metadata: dict) -> dict:
    """The payload with the observed metadata a USI spectrum has: no collision-energy field, only what is given."""
    out = copy.deepcopy(payload)
    out["observed"]["metadata"] = metadata
    out["metrics"].pop("acquisition", None)
    out["metrics"].pop("acquisition_provenance", None)
    return out


def test_usi_spectrum_shows_the_nce_from_its_scan_filter(tmp_path):
    payload = _usi_like(json.loads(PAYLOAD.read_text(encoding="utf-8")), {"scan_header": HEADER})
    # on main: "NA" (collision_energy() reads metadata fields and attributes only)
    assert _panel_energy(payload, tmp_path) == "28 (NCE, scan filter @hcd28.00); not used: ms2pip takes no collision energy"


def test_koina_prediction_shows_the_energy_it_used_and_its_source(tmp_path):
    payload = _usi_like(json.loads(PAYLOAD.read_text(encoding="utf-8")), {"scan_header": HEADER})
    payload["predicted"]["predictor_name"] = "koina"
    payload["predicted"]["metadata"] = {"collision_energy": 28.0, "collision_energy_source": "scan filter @hcd28.00"}
    assert _panel_energy(payload, tmp_path) == "28 NCE, used for the prediction (scan filter @hcd28.00)"


def test_absolute_energy_is_not_labelled_nce():
    timstof = {"mz": [100.0], "intensity": [1.0],
               "metadata": {"attributes": [{"accession": "MS:1000045", "name": "collision energy", "value": "42",
                                            "unitName": "electronvolt"}],
                            "instrument_model": "timsTOF Pro"}}
    energy = acquisition_metadata_summary(timstof)["collision_energy"]
    assert energy == "42 electronvolt" and "NCE" not in energy


def test_no_collision_energy_still_shows_na(tmp_path):
    payload = _usi_like(json.loads(PAYLOAD.read_text(encoding="utf-8")), {"scan_header": "FTMS + c NSI d Full ms2 723.8262 [120-1498]"})
    assert acquisition_metadata_summary(payload["observed"])["collision_energy"] is None
    assert _panel_energy(payload, tmp_path) == "NA"
