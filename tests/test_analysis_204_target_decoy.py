"""analyses/204_target_decoy runs end to end on a tiny input: two published spectra, the offline mock predictor (#204)."""

from __future__ import annotations

import csv
import importlib.util
import json
import random
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
_SPEC = importlib.util.spec_from_file_location("target_decoy", ROOT / "analyses" / "204_target_decoy" / "target_decoy.py")
td = importlib.util.module_from_spec(_SPEC)
_SPEC.loader.exec_module(td)

TINY = {
    "fig2": ("hela_instanovo", "22_hela_instanovo_top5/rank_2_scan_11648_EFHLNESGDPSSK_payload.json", "EFHLNESGDPSSK"),
    "s5a": ("proteometools_maxquant", "17_maxquant_top5/rank_2_scan_38257_HTYDDEFFTFK_payload.json", "HTYDDEFFTFK"),
}


@pytest.fixture
def tiny_spectra(tmp_path):
    path = tmp_path / "spectra.jsonl"
    with path.open("w", encoding="utf-8") as handle:
        for key, (dataset, payload, peptide) in TINY.items():
            observed = json.loads((ROOT / "examples" / payload).read_text(encoding="utf-8"))["observed"]
            handle.write(json.dumps({"dataset": dataset, "source": "figure", "psm": key, "peptidoform": peptide,
                                     "scan_number": observed["scan_number"], "spectrum_source": payload, "observed": observed}) + "\n")
    return path


def test_runs_on_a_tiny_input(tiny_spectra, tmp_path):
    out = tmp_path / "out"
    assert td.main(["--spectra", str(tiny_spectra), "--out", str(out), "--models", "mock", "--bootstrap", "20"]) == 0
    for name in ("scores.csv", "auc.csv", "sa_thresholds.csv", "coverage.csv", "provenance.json", "results.md", "spectra.jsonl",
                 "figure_204_target_decoy.pdf", "figure_204_target_decoy.png"):
        assert (out / name).is_file(), name
    scores = list(csv.DictReader((out / "scores.csv").open(encoding="utf-8")))
    assert len(scores) == len(TINY) * 3 and {r["role"] for r in scores} == {"correct", "shuffled", "reversed"}
    assert not any(r["error"] for r in scores if "error" in r)
    by = {(r["psm"], r["role"]): r for r in scores}
    for key in TINY:  # the identified sequence explains its spectrum better (model-free scores; the mock predicts nothing real)
        for decoy in ("shuffled", "reversed"):
            assert float(by[(key, "correct")]["hyperscore"]) > float(by[(key, decoy)]["hyperscore"])
            assert float(by[(key, "correct")]["xcorr"]) > float(by[(key, decoy)]["xcorr"])
    aucs = list(csv.DictReader((out / "auc.csv").open(encoding="utf-8")))
    assert {r["metric"] for r in aucs} == set(td.METRICS)
    results = (out / "results.md").read_text(encoding="utf-8")
    assert "The Figure 2 PSM" in results and "synthetic" in results
    assert "## Reading these numbers" in results and "upper bound" in results


def test_reading_notes_follow_the_aucs():
    def row(dataset, model, metric, value, low=None):
        return {"dataset": dataset, "model": model, "decoy": "shuffled", "metric": metric, "auc": value,
                "ci_low": value - 0.01 if low is None else low, "ci_high": min(1.0, value + 0.01)}
    level = [row("hela_instanovo", "prosit", "spectral_angle", 0.99), row("hela_instanovo", "ms2pip", "xcorr", 0.985),
             row("hela_instanovo", "ms2pip", "hyperscore", 0.995)]
    classic, upper = td.reading_notes(level)
    assert "comparable to the predicted-spectrum metrics here (overlapping 95% CIs)" in classic and "XCorr 0.985–0.985" in classic and "upper bound" in upper
    below = level[:2] + [row("hela_instanovo", "ms2pip", "hyperscore", 0.90)]
    classic, _ = td.reading_notes(below)
    assert "except Hyperscore on HeLa, InstaNovo (0.900 vs 0.990)" in classic
    close = level[:2] + [row("hela_instanovo", "ms2pip", "hyperscore", 0.975)]  # below the best's interval, but its own overlaps
    classic, _ = td.reading_notes(close)
    assert "comparable to the predicted-spectrum metrics here (overlapping 95% CIs)" in classic


def test_reversed_and_shuffled_keep_mass_c_terminus_and_modifications():
    peptide = "[UNIMOD:1]-DM[UNIMOD:35]HGVTSHLSNQELQDLVEFMK"
    assert td.reversed_sequence(peptide) == "[UNIMOD:1]-MFEVLDQLEQNSLHSTVGHM[UNIMOD:35]DK"
    assert td.reversed_sequence("ABAK") is None  # a palindrome has no distinct reversed sequence
    decoys = td.incorrect_sequences(peptide, random.Random(0))
    for decoy in decoys.values():
        head, tokens, tail = td.rm.residues(decoy)
        _, original, _ = td.rm.residues(peptide)
        assert head == "[UNIMOD:1]-" and tokens[-1] == "K" and sorted(tokens) == sorted(original) and decoy != peptide


def test_auc_and_bootstrap():
    assert td.auc([3, 4], [1, 2]) == 1.0
    assert td.auc([1, 2], [3, 4]) == 0.0
    assert td.auc([1, 1], [1, 1]) == 0.5  # ties count half
    assert td.auc([], [1]) is None
    pairs = [(0.9, 0.2), (0.8, 0.3), (0.4, 0.5), (0.7, 0.1)]
    point, low, high = td.auc_with_ci(pairs, 200, random.Random(1))
    assert point == pytest.approx(15 / 16) and low <= point <= high <= 1.0


def test_unknown_model_is_refused(tiny_spectra, tmp_path):
    with pytest.raises(SystemExit):
        td.parse_args(["--spectra", str(tiny_spectra), "--out", str(tmp_path / "o"), "--models", "prosit2019"])


def test_collision_energy_note_names_the_energy_used():
    rates = [{"dataset": "arabidopsis_fragpipe", "model": "prosit", "decoy": "shuffled", "threshold": 0.8, "tpr": 0.152}]
    cover = [{"dataset": "arabidopsis_fragpipe", "model": "prosit", "collision_energy": "27"}]
    note = td.collision_energy_note(rates, cover)
    assert "keeps 15% of the correct PSMs at SA ≥ 0.8" in note and "NCE 27" in note
    assert td.collision_energy_note(rates, []) is None
