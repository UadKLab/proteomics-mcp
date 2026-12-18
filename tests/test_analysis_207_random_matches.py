"""analyses/207_random_matches runs end to end on a tiny input: two published spectra, three shuffles (#207)."""

from __future__ import annotations

import csv
import importlib.util
import json
import random
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
_SPEC = importlib.util.spec_from_file_location("random_matches", ROOT / "analyses" / "207_random_matches" / "random_matches.py")
rm = importlib.util.module_from_spec(_SPEC)
_SPEC.loader.exec_module(rm)

TINY = {  # dataset -> a published example spectrum and its peptide
    "hela_instanovo": ("22_hela_instanovo_top5/rank_2_scan_11648_EFHLNESGDPSSK_payload.json", "EFHLNESGDPSSK"),
    "proteometools_maxquant": ("17_maxquant_top5/rank_2_scan_38257_HTYDDEFFTFK_payload.json", "HTYDDEFFTFK"),
}


@pytest.fixture
def tiny_spectra(tmp_path):
    path = tmp_path / "spectra.jsonl"
    with path.open("w", encoding="utf-8") as handle:
        for dataset, (payload, peptide) in TINY.items():
            observed = json.loads((ROOT / "examples" / payload).read_text(encoding="utf-8"))["observed"]
            handle.write(json.dumps({"dataset": dataset, "source": "figure", "psm": payload, "peptidoform": peptide,
                                     "scan_number": observed["scan_number"], "spectrum_source": payload, "observed": observed}) + "\n")
    return path


def test_runs_on_a_tiny_input(tiny_spectra, tmp_path):
    out = tmp_path / "out"
    assert rm.main(["--spectra", str(tiny_spectra), "--out", str(out), "--shuffles", "3"]) == 0
    for name in ("summary.csv", "per_spectrum.csv", "mass_errors.csv", "recommendation.json", "provenance.json", "results.md",
                 "figure_207_random_matches.png", "figure_207_random_matches.pdf", "supplementary_figure_207.pdf",
                 "supplementary_figure_207.png", "caption.md"):
        assert (out / name).is_file(), name
    summary = list(csv.DictReader((out / "summary.csv").open(encoding="utf-8")))
    assert len(summary) == len(TINY) * len(rm.FAMILY_SETS) * len(rm.TOLERANCES)
    for row in summary:
        if row["tolerance"] == "0.05 Da":
            assert float(row["recall_vs_0.05Da"]) == 1.0
        if (row["family_set"], row["tolerance"]) == rm.DEFAULT_SETTING:
            assert float(row["above_chance_kept_vs_default"]) == 1.0
        # the correct sequence matches more peaks than its shuffles, at every setting
        assert float(row["correct_median"]) > float(row["shuffled_median"])
    per_spectrum = list(csv.DictReader((out / "per_spectrum.csv").open(encoding="utf-8")))
    assert {int(r["shuffles"]) for r in per_spectrum} == {3}
    # narrower tolerances and fewer families never match more peaks
    by = {(r["dataset"], r["family_set"], r["tolerance"]): int(r["correct"]) for r in per_spectrum}
    for dataset in TINY:
        assert by[(dataset, "all", "5 ppm")] <= by[(dataset, "all", "50 ppm")]
        for tolerance in ("5 ppm", "0.05 Da"):
            assert by[(dataset, "hcd", tolerance)] <= by[(dataset, "all", tolerance)]
    assert "## Recommendation" in (out / "results.md").read_text(encoding="utf-8")
    assert (out / "supplementary_figure_207.pdf").read_bytes().startswith(b"%PDF")
    caption = (out / "caption.md").read_text(encoding="utf-8")
    assert "**(A)**" in caption and "**(B)**" in caption and "**(C)**" in caption and "Why 20 ppm" in caption
    assert json.loads((out / "provenance.json").read_text(encoding="utf-8"))["settings"]["shuffles"] == 3


def test_out_must_be_outside_the_repository(tiny_spectra):
    with pytest.raises(SystemExit):
        rm.parse_args(["--spectra", str(tiny_spectra), "--out", str(ROOT / "analyses" / "out")])


def test_shuffles_keep_composition_c_terminus_and_modifications():
    peptide = "[UNIMOD:1]-DM[UNIMOD:35]HGVTSHLSNQELQDLVEFMK"
    shuffles = rm.shuffled_sequences(peptide, 20, random.Random(0))
    assert len(shuffles) == len(set(shuffles)) == 20 and peptide not in shuffles
    head, tokens, tail = rm.residues(peptide)
    for shuffled in shuffles:
        h, t, tl = rm.residues(shuffled)
        assert (h, tl, t[-1]) == (head, tail, tokens[-1])
        assert sorted(t) == sorted(tokens)  # M[UNIMOD:35] moves as one residue
    assert rm.shuffled_sequences("AK", 5, random.Random(0)) == []  # nothing to shuffle


def test_precursor_check():
    assert rm.precursor_fits("EFHLNESGDPSSK", 723.8262127856738, 2)
    assert rm.precursor_fits("EFHLNESGDPSSK", 723.8262127856738 + 1.00335 / 2, 2)  # second isotope picked
    assert not rm.precursor_fits("EFHLNESGDPSSK", 723.8262127856738, 3)
    assert not rm.precursor_fits("EFHLNESGDPSSK", 724.2, 2)


def test_casanovo_scans_are_linked_only_when_unambiguous():
    pd_rows = [{"precursor_mz": 500.25, "precursor_charge": 2, "peptidoform": "PEPTIDEK", "scan_number": 10},
               {"precursor_mz": 600.3, "precursor_charge": 2, "peptidoform": "AAAK", "scan_number": 11},
               {"precursor_mz": 600.3, "precursor_charge": 2, "peptidoform": "AAAK", "scan_number": 12}]
    casanovo = [{"candidate_id": "0", "precursor_mz": 500.25, "precursor_charge": 2, "source_columns": {"targets": "PEPTIDEK"}},
                {"candidate_id": "1", "precursor_mz": 600.3, "precursor_charge": 2, "source_columns": {"targets": "AAAK"}},
                {"candidate_id": "2", "precursor_mz": 500.25, "precursor_charge": 3, "source_columns": {"targets": "PEPTIDEK"}}]
    assert rm.link_casanovo_scans(casanovo, pd_rows) == {"0": 10}


def test_recommendation_rule():
    def row(dataset, family, tolerance, kept, rate):
        return {"dataset": dataset, "family_set": family, "tolerance": tolerance, "above_chance_kept_vs_default": kept,
                "recall_vs_0.05Da": 0.5, "random_match_rate": rate}

    summary = [row(d, f, t, r, q) for d in ("a", "b") for f, t, r, q in
               [("all", "0.05 Da", 1.0, 0.5), ("all", "5 ppm", 0.80, 0.1), ("hcd", "10 ppm", 0.97, 0.2), ("hcd", "20 ppm", 0.99, 0.25)]]

    def errors(spread):
        return [{"dataset": d, "within50_p2.5_ppm": -spread, "within50_p97.5_ppm": spread / 2} for d in ("a", "b")]

    calibrated = rm.recommend(summary, errors(8.0))  # every dataset within +-8 ppm: 10 ppm covers it
    assert calibrated["recommended"]["tolerance"] == "10 ppm"
    spread = rm.recommend(summary, errors(18.0))  # one spreads to 18 ppm: 10 ppm does not cover it, 20 ppm does
    assert spread["recommended"]["tolerance"] == "20 ppm" and spread["decision_matches_rule"]
    assert spread["lowest_rate_without_calibration_condition"]["tolerance"] == "10 ppm"
    assert rm.tolerance_ppm("0.05 Da") == float("inf")


def test_signed_has_no_negative_zero():
    assert (rm.signed(-0.02, 1), rm.signed(-2.24, 1), rm.signed(1.01, 1)) == ("0.0", "-2.2", "+1.0")
