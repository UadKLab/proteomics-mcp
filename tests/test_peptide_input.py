"""A peptidoform that carries its charge ("PEPTIDE/2") is read once, and bad tool input fails before any prediction,
with a message that names the field (#196)."""

from __future__ import annotations

import asyncio
import json
from pathlib import Path

import pytest

from proteomics_mcp.cli import main as cli_main
from proteomics_mcp.core.peptide_input import check_charge, check_peptidoform, split_charge
from proteomics_mcp.models.schemas import CandidatePSM
from proteomics_mcp.predictors import koina
from proteomics_mcp.tools.workflows import predict_fragments_tool, score_spectrum_tool

ROOT = Path(__file__).resolve().parents[1]
PEPTIDE = "EFHLNESGDPSSK"  # the Figure 2 PSM
PAYLOAD = next((ROOT / "examples" / "19_proteome_discoverer_top5").glob("*_payload.json"))


def _without_timing(result: dict) -> dict:
    return {k: v for k, v in result.items() if k not in {"metadata"}}


def test_split_charge():
    assert split_charge("PEPTIDE/2", 2) == ("PEPTIDE", 2)
    assert split_charge("PEPTIDE/2", None) == ("PEPTIDE", 2)  # the suffix fills in a missing charge
    assert split_charge("PEPTIDE", 3) == ("PEPTIDE", 3)
    assert split_charge("PEPM[UNIMOD:35]K/3", "3") == ("PEPM[UNIMOD:35]K", 3)
    with pytest.raises(ValueError, match=r"'peptidoform' 'PEPTIDE/3' carries charge 3 .* but 'charge' is 2"):
        split_charge("PEPTIDE/3", 2)


@pytest.mark.parametrize(
    ("peptidoform", "charge", "message"),
    [
        ("PEPT1DE", 2, r"'peptidoform' 'PEPT1DE' has characters that are not amino-acid residues: '1'"),
        ("PEPTIDEB", 2, r"not amino-acid residues: 'B'"),
        ("", 2, r"'peptidoform' must be a non-empty peptide sequence"),
        ("PEPTIDE", 0, r"'charge' must be a positive integer, got 0"),
        ("PEPTIDE", "two", r"'charge' must be a positive integer, got 'two'"),
        ("PEPTIDE/3", 2, r"but 'charge' is 2"),
    ],
)
def test_bad_input_fails_before_prediction_and_names_the_field(monkeypatch, peptidoform, charge, message):
    import proteomics_mcp.tools.workflows as workflows

    def no_prediction(*args, **kwargs):
        raise AssertionError("a predictor was called")

    monkeypatch.setattr(workflows, "predict_fragments", no_prediction)
    with pytest.raises(ValueError, match=message):
        predict_fragments_tool(peptidoform, charge, backend="mock")


def test_valid_input_passes_the_checks():
    assert check_peptidoform("[UNIMOD:1]-M[UNIMOD:35]PEPC[UNIMOD:4]K") == "[UNIMOD:1]-M[UNIMOD:35]PEPC[UNIMOD:4]K"
    assert check_charge("+2") == 2 and check_charge(3.0) == 3


def test_candidate_keeps_the_charge_once():
    candidate = CandidatePSM(candidate_id="c", source_engine="x", peptidoform=f"{PEPTIDE}/2")
    assert (candidate.peptidoform, candidate.precursor_charge) == (PEPTIDE, 2)
    with pytest.raises(ValueError, match="'precursor_charge' is 3"):
        CandidatePSM(candidate_id="c", source_engine="x", peptidoform=f"{PEPTIDE}/2", precursor_charge=3)


def test_mock_prediction_and_scoring_are_the_same_with_the_suffix():
    assert predict_fragments_tool(f"{PEPTIDE}/2", 2, backend="mock") == predict_fragments_tool(PEPTIDE, 2, backend="mock")
    payload = json.loads(PAYLOAD.read_text(encoding="utf-8"))
    candidate = payload["metrics"]["candidate"]
    plain = {"candidate_id": "c", "source_engine": "x", "peptidoform": candidate["peptidoform"], "precursor_charge": candidate["precursor_charge"]}
    suffixed = {**plain, "peptidoform": f"{candidate['peptidoform']}/{candidate['precursor_charge']}"}
    a = score_spectrum_tool(plain, payload["observed"], predictor_backend="mock")
    b = score_spectrum_tool(suffixed, payload["observed"], predictor_backend="mock")
    for metric in ("spectral_angle", "matched_ion_count", "matched_ion_fraction", "xcorr", "hyperscore"):
        assert a[metric] == b[metric], metric


def test_koina_receives_the_peptide_without_the_suffix(monkeypatch, tmp_path):
    sent = []

    def capture(items, **kwargs):
        sent.extend(items)
        raise RuntimeError("stop before the network")

    monkeypatch.setattr(koina, "_request_koina_predictions", capture)
    with pytest.raises(RuntimeError, match="stop before the network"):
        koina.predict_fragments_koina_batch([(f"{PEPTIDE}/2", 2)], model="Prosit_2020_intensity_HCD", cache_dir=str(tmp_path))
    assert sent == [(PEPTIDE, 2)]


def test_ms2pip_single_and_batch_are_the_same_with_the_suffix(ms2pip_runtime):
    from proteomics_mcp.predictors.ms2pip import predict_fragments_ms2pip, predict_fragments_ms2pip_batch

    def ions(spectrum):
        return [(f.annotation, round(f.mz, 4), round(f.intensity, 6)) for f in spectrum.fragments]

    plain = predict_fragments_ms2pip(PEPTIDE, 2)
    assert ions(predict_fragments_ms2pip(f"{PEPTIDE}/2", 2)) == ions(plain)  # was "Could not parse ProForma sequence: .../2/2"
    batch = predict_fragments_ms2pip_batch([(f"{PEPTIDE}/2", 2), (PEPTIDE, 2)])
    assert ions(batch[0]) == ions(batch[1]) == ions(plain)


def test_cli_reads_the_suffix_and_refuses_a_conflict(capsys):
    cli_main(["predict-fragments", "--peptidoform", f"{PEPTIDE}/2", "--charge", "2", "--backend", "mock"])
    suffixed = json.loads(capsys.readouterr().out)
    cli_main(["predict-fragments", "--peptidoform", PEPTIDE, "--charge", "2", "--backend", "mock"])
    assert suffixed == json.loads(capsys.readouterr().out)
    with pytest.raises(ValueError, match="'charge' is 3"):
        cli_main(["predict-fragments", "--peptidoform", f"{PEPTIDE}/2", "--charge", "3", "--backend", "mock"])


def _call_tool(name: str, arguments: dict):
    from mcp import Client

    from proteomics_mcp.server import mcp

    async def call():
        async with Client(mcp) as client:
            return await client.call_tool(name, arguments)

    return asyncio.run(call())


@pytest.mark.parametrize(
    ("name", "arguments", "expected"),
    [
        ("predict_fragments", {"peptidoform": f"{PEPTIDE}/3", "charge": 2, "backend": "mock"}, "but 'charge' is 2"),
        ("predict_fragments", {"peptidoform": "PEPT1DE", "charge": 2, "backend": "mock"}, "'peptidoform' 'PEPT1DE' has characters"),
        ("score_spectrum", {"candidate": {"candidate_id": "c", "source_engine": "x", "peptidoform": "PEPT1DE"},
                            "observed": {"mz": [100.0], "intensity": [1.0]}, "predictor_backend": "mock"},
         "'candidate.peptidoform' 'PEPT1DE' has characters"),
        ("score_spectrum", {"candidate": {"candidate_id": "c", "source_engine": "x", "peptidoform": "PEPTIDE", "precursor_charge": 0},
                            "observed": {"mz": [100.0], "intensity": [1.0]}, "predictor_backend": "mock"},
         "'candidate.precursor_charge' must be a positive integer"),
    ],
    ids=["conflicting-charge", "bad-residue", "candidate-bad-residue", "candidate-bad-charge"],
)
def test_bad_input_reaches_the_mcp_client_with_the_field(name, arguments, expected):
    pytest.importorskip("mcp")
    result = _call_tool(name, arguments)
    assert result.is_error
    assert expected in result.content[0].text


def test_suffix_over_mcp_gives_the_same_prediction():
    pytest.importorskip("mcp")
    a = _call_tool("predict_fragments", {"peptidoform": f"{PEPTIDE}/2", "charge": 2, "backend": "mock"})
    b = _call_tool("predict_fragments", {"peptidoform": PEPTIDE, "charge": 2, "backend": "mock"})
    assert not a.is_error and a.content[0].text == b.content[0].text
