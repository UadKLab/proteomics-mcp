"""Batch scoring reads each spectrum table once per call, not once per row (#241, #86), and the lookups follow the
rules of load_spectrum_from_table."""

from __future__ import annotations

import pandas as pd
import pytest

from proteomics_mcp.core import spectrum_loader
from proteomics_mcp.core.spectrum_loader import SpectrumTableIndex, load_spectrum_from_table
from proteomics_mcp.tools import workflows

ROWS = 6


def _spectra(path):
    pd.DataFrame(
        {
            "source_file": ["runA.mzML"] * ROWS + ["runB.mzML", "runB.mzML"],
            "spectrum_id": [f"scan={s}" for s in range(1, ROWS + 1)] + ["scan=1", "scan=1"],
            "scan_number": list(range(1, ROWS + 1)) + [1, 1],
            "precursor_mz": [400.0 + s for s in range(ROWS)] + [900.0, 900.0],
            "precursor_charge": [2] * ROWS + [2, 2],
            "mz_array": [[100.0 + s, 200.0, 300.0] for s in range(ROWS)] + [[150.0], [150.0]],
            "intensity_array": [[1.0, 2.0, 3.0]] * ROWS + [[1.0], [1.0]],
        }
    ).to_feather(path)


def _candidates(path):
    path.write_text("experiment_name,scan_number,preds,log_probs\n"
                    + "".join(f"runA,{s},PEPTIDEK,-0.1\n" for s in range(1, ROWS + 1)), encoding="utf-8")


@pytest.fixture
def counted(monkeypatch):
    """Counts how often a spectrum table is read and its run names computed."""
    counts = {"read": 0, "run_names": 0}
    read, names = spectrum_loader.load_spectrum_table, spectrum_loader.spectra_run_names

    def counting_read(path):
        counts["read"] += 1
        return read(path)

    def counting_names(frame):
        counts["run_names"] += 1
        return names(frame)

    monkeypatch.setattr(spectrum_loader, "load_spectrum_table", counting_read)
    monkeypatch.setattr(spectrum_loader, "spectra_run_names", counting_names)
    return counts


def test_score_from_prediction_batch_reads_the_spectra_once(tmp_path, counted):
    spectra, table = tmp_path / "spectra.feather", tmp_path / "preds.csv"
    _spectra(spectra)
    _candidates(table)
    batch = workflows.build_prediction_batch_tool(path=str(table), output_prefix=str(tmp_path / "batch"), spectra_path=str(spectra),
                                                  adapter="instanovo", predictor_backend="mock")
    counted.update(read=0, run_names=0)
    result = workflows.score_from_prediction_batch_tool(manifest_path=batch["output_files"]["manifest_json"], spectra_path=str(spectra),
                                                         output_prefix=str(tmp_path / "scored"))
    scored = pd.read_csv(result["output_files"]["scored_csv"])
    assert len(scored) == ROWS and scored["spectral_angle"].notna().all()
    # on main: 6 reads and 6 run-name passes, one per row
    assert counted == {"read": 1, "run_names": 1}


def test_score_candidates_reads_the_spectra_once(tmp_path, counted):
    spectra, table = tmp_path / "spectra.feather", tmp_path / "preds.csv"
    _spectra(spectra)
    _candidates(table)
    result = workflows.score_candidates_tool(candidates_path=str(table), spectra_path=str(spectra), output_path=str(tmp_path / "scores.csv"),
                                             predictor_backend="mock")
    assert pd.read_csv(tmp_path / "scores.csv")["spectral_angle"].notna().sum() == ROWS
    assert counted == {"read": 1, "run_names": 1}  # on main: one of each per candidate (#86)


def test_index_lookups_follow_the_rules_of_the_one_shot_loader(tmp_path):
    spectra = tmp_path / "spectra.feather"
    _spectra(spectra)
    index = SpectrumTableIndex(spectra)
    lookups = [
        {"scan_number": 3, "experiment_name": "runA"},
        {"scan_number": 1, "experiment_name": "runB"},  # two identical copies: harmless
        {"spectrum_id": "scan=5", "experiment_name": "runA"},
        {"spectrum_index": 2, "experiment_name": "runA"},
        {"scan_number": 4},  # one run has scan 4
    ]
    for lookup in lookups:
        a, b = index.lookup(**lookup), load_spectrum_from_table(spectra, **lookup)
        assert (a.mz, a.intensity, a.scan_number, a.precursor_mz, a.spectrum_id) == (b.mz, b.intensity, b.scan_number, b.precursor_mz, b.spectrum_id)
    assert index.lookup(scan_number=3, experiment_name="runA").precursor_mz == 402.0
    for lookup, error in [({"scan_number": 3, "experiment_name": "typo"}, "No run named 'typo'"),
                          ({"scan_number": 99, "experiment_name": "runA"}, "No matching spectrum"),
                          ({"spectrum_index": 0}, "needs a run name")]:
        with pytest.raises(LookupError, match=error):
            index.lookup(**lookup)


def test_a_scan_in_two_runs_without_a_run_name_is_still_refused(tmp_path):
    spectra = tmp_path / "spectra.feather"
    pd.DataFrame({"source_file": ["runA.mzML", "runB.mzML"], "scan_number": [7, 7], "precursor_mz": [500.0, 600.0],
                  "mz_array": [[1.0], [2.0]], "intensity_array": [[1.0], [1.0]]}).to_feather(spectra)
    with pytest.raises(LookupError, match="2 different spectra match scan 7 in runs runA, runB"):
        SpectrumTableIndex(spectra).lookup(scan_number=7)
