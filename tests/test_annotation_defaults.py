"""Annotation defaults are 20 ppm with a, b, y, immonium and precursor ions, as decided in #207, on every surface; both
stay settings, and the 0.2.0 output can be reproduced (#202). Scoring keeps its own tolerance."""

from __future__ import annotations

import inspect
import json
from pathlib import Path

import pytest

from proteomics_mcp.cli import build_parser
from proteomics_mcp.config import ProteomicsMCPConfig
from proteomics_mcp.core.annotation import annotate_observed_ions
from proteomics_mcp.core.visualization import render_annotated_observed_spectrum_html, render_static_spectrum
from proteomics_mcp.models.schemas import ObservedSpectrum
from proteomics_mcp.tools import workflows

ROOT = Path(__file__).resolve().parents[1]
PAYLOAD = json.loads((ROOT / "examples" / "22_hela_instanovo_top5" / "rank_2_scan_11648_EFHLNESGDPSSK_payload.json").read_text())
DEFAULTS = {"tolerance": 20.0, "tolerance_unit": "ppm", "ion_types": "a,b,y,immonium,precursor"}
FUNCTIONS = [annotate_observed_ions, render_annotated_observed_spectrum_html, render_static_spectrum,
             workflows.annotate_observed_spectrum_tool, workflows.render_annotated_observed_spectrum_tool, workflows.render_static_spectrum_tool]


@pytest.mark.parametrize("function", FUNCTIONS, ids=[f.__name__ for f in FUNCTIONS])
def test_python_defaults(function):
    parameters = inspect.signature(function).parameters
    assert {name: parameters[name].default for name in DEFAULTS} == DEFAULTS


@pytest.mark.parametrize("command", ["annotate-observed-spectrum", "render-annotated-observed-spectrum", "render-static-spectrum"])
def test_cli_defaults(command):
    parser = build_parser()
    subparser = parser._subparsers._group_actions[0].choices[command]
    defaults = {action.dest: action.default for action in subparser._actions}
    assert {name: defaults[name] for name in DEFAULTS} == DEFAULTS


@pytest.mark.parametrize("tool", ["annotate_observed_spectrum", "render_annotated_observed_spectrum", "render_static_spectrum"])
def test_mcp_defaults(tool):
    server = pytest.importorskip("proteomics_mcp.server")
    if server.mcp is None:
        pytest.skip("the mcp package is not installed")
    schema = next(t for t in server.mcp._tool_manager.list_tools() if t.name == tool).parameters["properties"]
    assert {name: schema[name].get("default") for name in DEFAULTS} == DEFAULTS


def test_default_annotation_of_the_figure2_spectrum():
    observed = ObservedSpectrum(**PAYLOAD["observed"])
    peptidoform = PAYLOAD["metrics"]["candidate"]["peptidoform"]
    new = annotate_observed_ions(observed, peptidoform=peptidoform)
    assert (new["tolerance"], new["tolerance_unit"]) == (20.0, "ppm")  # the result records the settings used
    assert set(new["ion_type_counts"]) <= {"a", "b", "y", "immonium", "precursor"}
    assert all(abs(m["mz_error"]) <= 20.0 and m["mz_error_unit"] == "ppm" for m in new["matches"])
    assert new["annotated_peak_count"] == 27


def test_the_020_output_can_be_selected_and_explicit_arguments_win():
    observed = ObservedSpectrum(**PAYLOAD["observed"])
    peptidoform = PAYLOAD["metrics"]["candidate"]["peptidoform"]
    old = annotate_observed_ions(observed, peptidoform=peptidoform, tolerance=0.05, tolerance_unit="Da", ion_types="by")
    assert (old["annotated_peak_count"], old["ion_type_counts"]) == (25, {"b": 12, "y": 13})  # the 0.2.0 default output
    assert all(m["mz_error_unit"] == "Da" for m in old["matches"])
    wide = annotate_observed_ions(observed, peptidoform=peptidoform, ion_types="all")
    assert wide["ion_types"] != new_default_ion_types()


def new_default_ion_types() -> str:
    return annotate_observed_ions(ObservedSpectrum(mz=[100.0], intensity=[1.0]), peptidoform="PEPTIDE")["ion_types"]


def test_scoring_keeps_its_tolerance():
    config = ProteomicsMCPConfig()
    assert (config.tolerance, config.tolerance_unit, config.annotation_ion_types) == (0.05, "Da", "by")
