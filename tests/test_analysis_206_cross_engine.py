"""analyses/206_cross_engine runs end to end on a tiny input: five published PD PSMs, a hand-made Casanovo table with one
case of each kind, and the offline mock predictor (#206)."""

from __future__ import annotations

import csv
import importlib.util
import json
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
_SPEC = importlib.util.spec_from_file_location("cross_engine", ROOT / "analyses" / "206_cross_engine" / "cross_engine.py")
ce = importlib.util.module_from_spec(_SPEC)
_SPEC.loader.exec_module(ce)

PD_EXAMPLES = ROOT / "examples" / "19_proteome_discoverer_top5"
# scan -> Casanovo's prediction (None: no row; "": an empty prediction)
CASANOVO = {
    23638: "EVAFELDKTPVLTGDAPGFLVNR",  # PD: EVAFELDKTPVITGDAPGFIVNR -> agrees, I/L only
    24381: "DMHGVTSHLSNQELQDLVEFM[Oxidation]K",  # PD: DM[UNIMOD:35]HGV... -> other modifications
    17557: "YVRSPGIISEDDDTEILGSDR",  # PD: YVSRPGIISEDDDTEILGSDR -> different sequence
    24820: "",  # empty prediction
    25242: None,  # no prediction
}
MS2_SCANS = 10
HIGH_CONFIDENCE = 17557  # Casanovo is sure of its (different) peptide here: listed in candidates.csv


@pytest.fixture
def tiny(tmp_path):
    import openpyxl

    payloads = {int(json.loads(p.read_text(encoding="utf-8"))["metrics"]["candidate"]["scan_number"]): json.loads(p.read_text(encoding="utf-8"))
                for p in sorted(PD_EXAMPLES.glob("*_payload.json"))}
    assert set(payloads) == set(CASANOVO)
    book = openpyxl.Workbook()
    sheet = book.active
    sheet.title = "PSMs"
    columns = list(next(iter(payloads.values()))["metrics"]["candidate"]["source_columns"])
    sheet.append(columns)
    for payload in payloads.values():
        source = payload["metrics"]["candidate"]["source_columns"]
        sheet.append([source.get(c) for c in columns])
    pd_table = tmp_path / "pd.xlsx"
    book.save(pd_table)

    casanovo_table = tmp_path / "casanovo.csv"
    with casanovo_table.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(["prediction_id", "predictions", "targets", "log_probs", "predictable", "precursor_mz", "precursor_charge", "group"])
        for index, (scan, prediction) in enumerate(CASANOVO.items()):
            if prediction is None:
                continue
            candidate = payloads[scan]["metrics"]["candidate"]
            writer.writerow([index, prediction, candidate["peptidoform"], (-0.01 if scan == HIGH_CONFIDENCE else -0.5) if prediction else "", bool(prediction),
                             f"{float(candidate['precursor_mz']):.5f}", candidate["precursor_charge"], ce.RUN])

    spectra = tmp_path / "spectra.jsonl"
    with spectra.open("w", encoding="utf-8") as handle:
        handle.write(json.dumps({"header": True, "run": ce.RUN, "ms2_scans": MS2_SCANS}) + "\n")
        for scan, payload in payloads.items():
            handle.write(json.dumps({"scan_number": scan, "observed": payload["observed"]}) + "\n")
    return pd_table, casanovo_table, spectra


def test_runs_on_a_tiny_input(tiny, tmp_path):
    pd_table, casanovo_table, spectra = tiny
    out = tmp_path / "out"
    assert ce.main(["--out", str(out), "--pd-table", str(pd_table), "--casanovo-table", str(casanovo_table), "--spectra", str(spectra),
                    "--models", "mock"]) == 0
    for name in ("joined.csv", "unplaced.csv", "overlap.csv", "scores.csv", "metric_summary.csv", "disagreements.csv", "by_confidence.csv",
                 "coverage.csv", "candidates.csv", "provenance.json", "results.md", "spectra.jsonl.gz", "figure_206_cross_engine.pdf", "figure_206_cross_engine.png"):
        assert (out / name).is_file(), name
    joined = {int(r["scan_number"]): r for r in csv.DictReader((out / "joined.csv").open(encoding="utf-8"))}
    assert {s: r["category"] for s, r in joined.items()} == {
        23638: "agree", 24381: "modifications", 17557: "sequence",
        24820: "pd_only: empty Casanovo prediction", 25242: "pd_only: no Casanovo prediction"}
    assert joined[23638]["il_only"] == "True"
    over = {r["category"]: int(r["scans"]) for r in csv.DictReader((out / "overlap.csv").open(encoding="utf-8"))}
    assert over["Casanovo only"] == 0 and over["neither"] == MS2_SCANS - len(CASANOVO) and over["shared"] == 3
    scores = list(csv.DictReader((out / "scores.csv").open(encoding="utf-8")))
    assert sorted((r["scan_number"], r["role"]) for r in scores) == sorted(
        [("23638", "agree"), ("24381", "pd"), ("24381", "casanovo"), ("17557", "pd"), ("17557", "casanovo")])
    assert not any(r.get("error") for r in scores)
    results = (out / "results.md").read_text(encoding="utf-8")
    assert "not ground truth" in results and "Casanovo alone" in results and "Examples in panel C" in results
    assert "Limitation: Casanovo's coverage" in results and "candidates, not conclusions" in results
    assert "Split by whether Casanovo's peptide fits the precursor mass" in results
    candidates = list(csv.DictReader((out / "candidates.csv").open(encoding="utf-8")))
    assert [int(r["scan_number"]) for r in candidates] == [HIGH_CONFIDENCE]
    wins = list(csv.DictReader((out / "disagreements.csv").open(encoding="utf-8")))
    assert {r["casanovo_precursor"] for r in wins} == {"any", "fits", "does not fit"}
    for row in (r for r in wins if r["disagreement"] == "all" and r["metric"] == "spectral_angle"):
        split = [w for w in wins if (w["model"], w["metric"], w["disagreement"]) == (row["model"], row["metric"], "all")]
        if row["casanovo_precursor"] == "any":
            assert int(row["pairs"]) == sum(int(w["pairs"]) for w in split if w["casanovo_precursor"] != "any") == 2


def test_compare_and_join_rules():
    assert ce.compare("PEPTIDEK", "PEPTLDEK") == "agree"  # I = L
    assert ce.il_equal("M[UNIMOD:35]IK") == "M[UNIMOD:35]LK"  # the modification name is left alone
    assert ce.compare("PEPM[UNIMOD:35]K", "PEPMK") == "modifications"
    assert ce.compare("PEPTIDEK", "PEPTIDEKK") == "sequence"
    psm = {"peptidoform": "SYELPK", "source_columns": {"Modifications": "N-Term(Prot)(Met-loss)"}}
    assert ce.label_matches(psm, "MSYELPK") == "initiator Met"
    assert ce.label_matches({"peptidoform": "SYELPK", "source_columns": {}}, "MSYELPK") is None
    assert ce.label_matches(psm, "SYELPK") == "label"


def test_prosit_limits_are_checked_before_asking_koina():
    assert ce.unsupported("prosit", "PEPTN[UNIMOD:7]K", 2).startswith("modification")
    assert ce.unsupported("prosit", "A" * 31, 2).startswith("longer")
    assert ce.unsupported("prosit", "PEPM[UNIMOD:35]C[UNIMOD:4]K", 2) is None
    assert ce.unsupported("ms2pip", "PEPTN[UNIMOD:7]K", 2) is None


def test_not_scored_reasons_are_grouped():
    scores = [{"model": "prosit", "error": e} for e in (
        "modification Prosit 2020 does not take (UNIMOD:7)", "modification Prosit 2020 does not take (UNIMOD:1, UNIMOD:7)",
        "URLError: <urlopen error [Errno 8] nodename nor servname provided>", "TimeoutError: timed out",
        "ValueError: Prosit_2020_intensity_HCD currently expects peptide length <= 30 residues; got 31.",
        "ValueError: Prosit_2020_intensity_HCD currently expects peptide length <= 30 residues; got 34.")] + [{"model": "prosit"}]
    (row,) = ce.coverage(scores, ["prosit"])
    assert (row["scored"], row["not_scored"]) == (1, 6)
    assert "2 modification Prosit 2020 does not take (UNIMOD:7 2, UNIMOD:1 1)" in row["reasons"]
    assert f"2 Koina not reachable after {ce.KOINA_TRIES} tries" in row["reasons"]
    assert "2 ValueError: Prosit_2020_intensity_HCD currently expects peptide length <= 30 residues; got N." in row["reasons"]


def test_koina_retries_wait_longer_each_time():
    assert [ce.retry_wait(a) for a in range(1, ce.KOINA_TRIES)] == [5, 10, 20, 40, 60]
