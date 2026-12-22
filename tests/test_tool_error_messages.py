"""Errors inside tools reach the MCP client and the CLI with their message, naming the input and the reason, without
internal paths or tracebacks (#197). Unexpected errors stay masked (tests/test_cli_mcp_imports.py)."""

from __future__ import annotations

import asyncio
import io
import json
import subprocess
import sys
import urllib.error
from pathlib import Path

import pytest

import proteomics_mcp
from proteomics_mcp.cli import run as cli_run
from proteomics_mcp.errors import PredictionError
from proteomics_mcp.predictors import koina

mcp_module = pytest.importorskip("mcp")

import proteomics_mcp.server as server_module  # noqa: E402

PACKAGE_DIR = str(Path(proteomics_mcp.__file__).resolve().parent)


def _call_tool(name: str, arguments: dict):
    from mcp import Client

    async def call():
        async with Client(server_module.mcp) as client:
            return await client.call_tool(name, arguments)

    return asyncio.run(call())


@pytest.mark.parametrize(
    ("peptidoform", "expected"),
    [
        # since #196 the tool refuses it before MS2PIP runs; the predictor's own conversion is tested below
        ("PEPTIDEB1", "'peptidoform' 'PEPTIDEB1' has characters that are not amino-acid residues"),
        ("A" * 120, "120 residues; MS2PIP takes at most 100"),
    ],
    ids=["unparseable", "too-long"],
)
def test_ms2pip_input_errors_reach_the_client(ms2pip_runtime, peptidoform, expected):
    # on main both were "Error executing tool predict_fragments": a psm_utils PeptidoformException and a RuntimeError
    result = _call_tool("predict_fragments", {"peptidoform": peptidoform, "charge": 2, "backend": "ms2pip"})
    assert result.is_error
    text = result.content[0].text
    assert expected in text  # the SDK prefixes it with "Error executing tool predict_fragments: "
    assert text != "Error executing tool predict_fragments" and "Traceback" not in text


def test_ms2pip_parse_error_becomes_a_prediction_error(ms2pip_runtime):
    from proteomics_mcp.predictors.ms2pip import predict_fragments_ms2pip, predict_fragments_ms2pip_batch

    for predict in (lambda: predict_fragments_ms2pip("PEPTIDEB1", 2), lambda: predict_fragments_ms2pip_batch([("PEPTIDEB1", 2)])):
        with pytest.raises(PredictionError, match="MS2PIP cannot predict 'PEPTIDEB1' with charge 2: not a peptidoform psm_utils can parse"):
            predict()


def test_prediction_error_is_actionable():
    error = PredictionError("MS2PIP", "PEPTIDE", 2, "the reason")
    assert isinstance(error, ValueError)
    assert str(error) == "MS2PIP cannot predict 'PEPTIDE' with charge 2: the reason"


def test_koina_refusal_reaches_the_client_with_koinas_reason(monkeypatch, tmp_path):
    body = json.dumps({"error": "in ensemble 'Prosit_2020_intensity_HCD', Failed to process the request(s): TypeError"}).encode()

    def refuse(req, timeout):
        if req.full_url.endswith("/infer"):
            raise urllib.error.HTTPError(req.full_url, 400, "Bad Request", {}, io.BytesIO(body))
        return io.BytesIO(json.dumps({"inputs": [{"name": "peptide_sequences", "shape": [-1, 1], "datatype": "BYTES"},
                                                  {"name": "precursor_charges", "shape": [-1, 1], "datatype": "INT32"}]}).encode())

    monkeypatch.setattr(koina, "_urlopen", refuse)
    koina._describe_koina_model_cached.cache_clear()
    result = _call_tool("predict_fragments", {"peptidoform": "[UNIMOD:1]-PEPTIDEK", "charge": 2, "backend": "koina",
                                              "model": "Prosit_2020_intensity_HCD"})
    koina._describe_koina_model_cached.cache_clear()
    assert result.is_error
    text = result.content[0].text
    assert "Koina model Prosit_2020_intensity_HCD refused '[UNIMOD:1]-PEPTIDEK' (HTTP 400)" in text
    assert "N-terminal acetylation is refused" in text and "Failed to process the request(s)" in text


def test_internal_paths_are_removed_but_the_users_paths_kept(monkeypatch, tmp_path):
    internal = str(Path(PACKAGE_DIR) / "core" / "annotation.py")

    def fail(*args, **kwargs):
        raise ValueError(f"cannot read {internal} for {tmp_path / 'my_table.csv'}")

    monkeypatch.setattr(server_module, "predict_fragments_tool", fail)
    result = _call_tool("predict_fragments", {"peptidoform": "PEPTIDE", "charge": 2})
    text = result.content[0].text
    assert result.is_error and PACKAGE_DIR not in text and "<internal>" in text
    assert str(tmp_path / "my_table.csv") in text  # the user's own file stays named


def test_cli_prints_the_message_without_a_traceback(capsys):
    with pytest.raises(SystemExit) as exit_info:
        cli_run(["predict-fragments", "--peptidoform", "PEPTIDE", "--charge", "2", "--backend", "not_a_backend"])
    assert exit_info.value.code == 1
    err = capsys.readouterr().err
    assert err.strip() == "proteomics-mcp: error: ValueError: Unsupported predictor backend: not_a_backend"


def test_cli_command_exits_non_zero_without_a_traceback(tmp_path):
    process = subprocess.run(
        [sys.executable, "-m", "proteomics_mcp.cli", "load-candidates", "--path", str(tmp_path / "missing.csv"), "--adapter", "fragpipe"],
        capture_output=True, text=True, check=False,
    )
    assert process.returncode == 1
    assert "Traceback" not in process.stderr
    assert "proteomics-mcp: error: FileNotFoundError" in process.stderr and "missing.csv" in process.stderr


def test_cli_still_shows_a_traceback_for_a_defect(monkeypatch):
    import proteomics_mcp.cli as cli

    def crash(argv=None):
        raise RuntimeError("a defect")

    monkeypatch.setattr(cli, "main", crash)
    with pytest.raises(RuntimeError, match="a defect"):
        cli.run([])
