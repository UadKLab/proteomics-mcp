from __future__ import annotations

import json
import os
import sys
import types
from pathlib import Path

import pytest

import proteomics_mcp.core.visualization as visualization
from proteomics_mcp.core.visualization import (
    build_spectrum_payload,
    observed_spectrum_metrics,
    render_annotated_observed_spectrum_html,
    render_observed_spectrum_html,
    render_spectrum_comparison_html,
    render_static_spectrum,
)
from proteomics_mcp.core.scoring import score_candidate_spectrum
from proteomics_mcp.models.schemas import CandidatePSM, ObservedSpectrum, PredictedFragment, PredictedSpectrum, SpectrumMetricResult
from proteomics_mcp.predictors.mock import mock_predicted_spectrum
from proteomics_mcp.predictors.ms2pip import (
    MissingOpenMPError,
    _ms2pip_proforma,
    _predict_fragments_ms2pip_cached,
    predict_fragments_ms2pip,
    predict_fragments_ms2pip_batch,
)
from proteomics_mcp.tools.workflows import render_spectra_batch_tool


@pytest.mark.usefixtures("ms2pip_runtime")
def test_ms2pip_wrapper_requires_dependency_when_absent():
    try:
        import ms2pip  # noqa: F401
    except ImportError:
        try:
            predict_fragments_ms2pip("PEPTIDE", 2)
        except RuntimeError as exc:
            assert "ms2pip" in str(exc).lower()
        else:
            raise AssertionError("Expected RuntimeError when ms2pip is absent")


def _break_ms2pip_import(monkeypatch, message):
    """Make `from ms2pip.core import ...` raise like xgboost does when its native library cannot load."""

    class _BrokenModule(types.ModuleType):
        def __getattr__(self, name):
            raise OSError(message)

    monkeypatch.setitem(sys.modules, "ms2pip", types.ModuleType("ms2pip"))
    monkeypatch.setitem(sys.modules, "ms2pip.core", _BrokenModule("ms2pip.core"))
    _predict_fragments_ms2pip_cached.cache_clear()


LIBOMP_LOAD_ERROR = "XGBoost Library (libxgboost.dylib) could not be loaded. Library not loaded: @rpath/libomp.dylib"


@pytest.mark.parametrize("call", [
    lambda: predict_fragments_ms2pip("PEPTIDE", 2),
    lambda: predict_fragments_ms2pip_batch([("PEPTIDE", 2)]),
], ids=["single", "batch"])
def test_ms2pip_missing_libomp_on_macos_raises_actionable_error(monkeypatch, call):
    _break_ms2pip_import(monkeypatch, LIBOMP_LOAD_ERROR)
    monkeypatch.setattr(sys, "platform", "darwin")

    with pytest.raises(MissingOpenMPError, match="brew install libomp") as excinfo:
        call()
    assert "libomp" in str(excinfo.value.__cause__)


def test_ms2pip_other_load_errors_are_not_rewritten(monkeypatch):
    _break_ms2pip_import(monkeypatch, "unrelated native library failure")
    monkeypatch.setattr(sys, "platform", "darwin")

    with pytest.raises(OSError, match="unrelated native library failure"):
        predict_fragments_ms2pip("PEPTIDE", 2)


def test_ms2pip_libomp_hint_is_macos_only(monkeypatch):
    _break_ms2pip_import(monkeypatch, LIBOMP_LOAD_ERROR)
    monkeypatch.setattr(sys, "platform", "linux")

    with pytest.raises(OSError, match="libomp"):
        predict_fragments_ms2pip("PEPTIDE", 2)


def test_ms2pip_prediction_records_the_installed_ms2pip_version():
    """MS2PIP releases predict slightly differently (#23), so each prediction records the version (#22)."""
    from importlib.metadata import version

    from proteomics_mcp.predictors.ms2pip import _predicted_spectrum_from_result

    result = types.SimpleNamespace(theoretical_mz={"b": [98.06, 227.10], "y": [148.06, 263.09]},
                                   predicted_intensity={"b": [-3.0, -1.0], "y": [-2.0, 0.0]})
    predicted = _predicted_spectrum_from_result(result, "PEPTIDE", 2, model="HCD")

    assert predicted.predictor_name == "ms2pip"
    assert predicted.predictor_version == version("ms2pip")


@pytest.mark.network
@pytest.mark.usefixtures("ms2pip_runtime")
def test_ms2pip_auto_uses_charge2_fragments_for_charge3_precursor():
    try:
        import ms2pip  # noqa: F401
    except ImportError:
        return

    predicted = predict_fragments_ms2pip("PEPTIDE", 3, model="HCD")

    assert predicted.model == "HCDch2"
    assert predicted.metadata["max_fragment_charge"] == 2
    assert max(fragment.charge for fragment in predicted.fragments) == 2
    assert {fragment.charge for fragment in predicted.fragments} == {1, 2}


@pytest.mark.network
@pytest.mark.usefixtures("ms2pip_runtime")
def test_ms2pip_explicit_max_fragment_charge_filters_charge2_fragments():
    try:
        import ms2pip  # noqa: F401
    except ImportError:
        return

    predicted = predict_fragments_ms2pip("PEPTIDE", 3, model="HCD", max_fragment_charge=1)

    assert predicted.model == "HCD"
    assert predicted.metadata["max_fragment_charge"] == 1
    assert {fragment.charge for fragment in predicted.fragments} == {1}


@pytest.mark.network
@pytest.mark.usefixtures("ms2pip_runtime")
def test_ms2pip_batch_wrapper_retains_request_order():
    try:
        import ms2pip  # noqa: F401
    except ImportError:
        return

    predictions = predict_fragments_ms2pip_batch([("PEPTIDE", 2), ("PEPTIDER", 3)], model="HCD", processes=1)

    assert [prediction.peptidoform for prediction in predictions] == ["PEPTIDE", "PEPTIDER"]
    assert [prediction.precursor_charge for prediction in predictions] == [2, 3]
    assert max(fragment.charge for fragment in predictions[1].fragments) == 2


def test_ms2pip_gets_grouped_n_terminal_modifications_as_one_mass():
    # psm_utils can't parse InstaNovo 1.3's [UNIMOD:5][UNIMOD:385]-PEPTIDEK: Carbamyl 43.005813 + Ammonia-loss -17.026549
    assert _ms2pip_proforma("[UNIMOD:5][UNIMOD:385]-PEPTIDEK") == "[+25.979264]-PEPTIDEK"
    assert _ms2pip_proforma("[UNIMOD:1]-PEPTIDEK") == "[UNIMOD:1]-PEPTIDEK"
    assert _ms2pip_proforma("PEPTIDEK") == "PEPTIDEK"


@pytest.mark.network
@pytest.mark.usefixtures("ms2pip_runtime")
def test_ms2pip_predicts_grouped_n_terminal_modifications():
    try:
        import ms2pip  # noqa: F401
    except ImportError:
        return

    single = predict_fragments_ms2pip("[UNIMOD:5][UNIMOD:385]-PEPTIDEK", 2, model="HCD")
    batch = predict_fragments_ms2pip_batch([("[UNIMOD:5][UNIMOD:385]-PEPTIDEK", 2), ("PEPTIDEK", 2)], model="HCD", processes=1)

    # Predictions keep InstaNovo's spelling
    assert single.peptidoform == "[UNIMOD:5][UNIMOD:385]-PEPTIDEK"
    assert single.fragments
    assert [prediction.peptidoform for prediction in batch] == ["[UNIMOD:5][UNIMOD:385]-PEPTIDEK", "PEPTIDEK"]


def test_render_html_contains_plotly_download_config(tmp_path):
    observed = ObservedSpectrum(
        mz=[100.0],
        intensity=[10.0],
        rt_seconds=125.0,
        metadata={
            "attributes": [
                {"accession": "MS:1000422", "name": "higher energy beam-type collision-induced dissociation"},
                {"accession": "MS:1000045", "name": "collision energy", "value": 30, "unitName": "electronvolt"},
                {"accession": "MS:1000463", "name": "instrument", "value": "Orbitrap Fusion Lumos"},
                {"accession": "MS:1000484", "name": "orbitrap"},
            ]
        },
    )
    predicted = mock_predicted_spectrum("PEPTIDE", 2)
    payload = build_spectrum_payload(observed, predicted)
    output = tmp_path / "plot.html"

    html = render_spectrum_comparison_html(payload, output)

    assert "Plotly.newPlot" in html
    assert "toImageButtonOptions" in html
    assert "modeBarButtons: [" in html
    assert "['zoom2d', 'pan2d']" in html
    assert "['zoomIn2d', 'zoomOut2d', 'autoScale2d']" in html
    assert "'select2d'" not in html
    assert "'lasso2d'" not in html
    assert "'resetScale2d'" not in html
    assert "document.getElementById('download-svg')" not in html
    assert "document.getElementById('download-pdf')" not in html
    assert "name: 'Download SVG'" not in html
    assert "name: 'Print / Save PDF'" not in html
    assert 'id="save-spectrum-pdf"' not in html
    assert "Save plot as PDF" not in html
    assert "name: 'Print page / Save PDF'" in html
    assert "name: 'Toggle dark mode'" in html
    assert "prefers-color-scheme: dark" in html
    assert "#111827" in html
    assert "#9792E3" in html
    assert "#B8336A" in html
    assert "showgrid: false" in html
    assert "tickformat: '.2f'" in html
    assert "Relative intensity; observed positive, predicted mirrored below zero" in html
    assert "predicted intensity=%{customdata:.3e}" in html
    assert "Predicted unmatched labels" not in html
    assert "hover area" in html
    assert '"marker": {"color": "rgba(0,0,0,0)", "size": 12}' in html
    assert "hoverlabel:" in html
    assert "hoverBg" in html
    assert "rgba(255, 255, 255, 0.96)" in html
    assert output.read_text(encoding="utf-8") == html


def test_fragment_sequence_toggle_uses_compact_modified_sequence(tmp_path):
    observed = ObservedSpectrum(mz=[100.0], intensity=[10.0])
    predicted = PredictedSpectrum(
        peptidoform="PEPM[UNIMOD:35]TIDE",
        precursor_charge=2,
        fragments=[PredictedFragment(mz=100.0, intensity=1.0, annotation="b4+", ion_type="b", ordinal=4, charge=1)],
        predictor_name="mock",
        model="mock",
    )
    candidate = CandidatePSM(candidate_id="c1", source_engine="test", peptidoform=predicted.peptidoform, precursor_charge=2)
    result = score_candidate_spectrum(candidate=candidate, observed=observed, predicted=predicted)
    html = render_spectrum_comparison_html(build_spectrum_payload(observed, predicted, result), tmp_path / "modified.html")

    assert "PEPM(ox)" in html


def test_render_observed_spectrum_contains_observed_only_metrics(tmp_path):
    observed = ObservedSpectrum(
        mz=[100.0, 101.0, 200.0],
        intensity=[10.0, 30.0, 5.0],
        precursor_mz=100.5,
        metadata={"attributes": [{"accession": "MS:1000024", "name": "resolving power", "value": 60000}]},
    )

    metrics = observed_spectrum_metrics(observed.model_dump())
    html = render_observed_spectrum_html(observed.model_dump(), tmp_path / "observed.html")

    assert 'id="save-spectrum-pdf"' not in html
    assert "Save plot as PDF" not in html
    assert "name: 'Print page / Save PDF'" in html

    assert metrics["peak_count"] == 3
    assert metrics["tic"] == 45.0
    assert metrics["base_peak_mz"] == 101.0
    assert "Observed Spectrum" in html
    assert "Prediction Metadata" in html
    assert "Fragmentation method" in html
    assert "Isolation target m/z" in html
    assert "Scan resolution" in html
    assert "60000" in html
    assert "Spectrum USI" in html
    assert "Predicted sequence" not in html
    assert "Predictor" not in html
    assert "Acquisition" not in html
    assert "Base peak m/z" in html
    assert "Precursor region" not in html
    assert "m/z min" not in html
    assert "m/z max" not in html
    assert "Mean intensity" not in html
    assert "Predicted spectrum" not in html
    assert "#068D9D" in html
    assert "observed hover area" in html


def test_render_static_spectrum_writes_mirror_svg(tmp_path):
    observed = ObservedSpectrum(mz=[100.0, 150.0], intensity=[10.0, 20.0], precursor_charge=2)
    predicted = mock_predicted_spectrum("PEPTIDE", 2)
    output = tmp_path / "mirror.svg"

    rendered = render_static_spectrum(build_spectrum_payload(observed, predicted), output, view="mirror", label_top_n=0)

    assert rendered == output
    text = output.read_text(encoding="utf-8")
    assert "<svg" in text
    assert "b-ions observed" in text
    assert "y-ions observed" in text


def test_render_static_spectrum_writes_annotated_svg(monkeypatch, tmp_path):
    def fake_annotate(*_, **kwargs):
        return {
            "annotations": ["b1+", "a1+"],
            "matches": [
                {"observed_index": 0, "annotation": "b1+", "ion_type": "b"},
                {"observed_index": 1, "annotation": "a1+", "ion_type": "a"},
            ],
        }

    monkeypatch.setattr(visualization, "annotate_observed_ions", fake_annotate)
    output = tmp_path / "annotated.svg"
    render_static_spectrum(
        {"observed": ObservedSpectrum(mz=[100.0, 150.0], intensity=[10.0, 20.0], precursor_charge=2).model_dump(), "metrics": {"candidate": {"peptidoform": "PEPTIDE"}}},
        output,
        view="annotated",
        include_fragment_sequences=True,
    )

    text = output.read_text(encoding="utf-8")
    assert "Annotated observed spectrum" in text
    assert "b-ions" in text
    assert "a1+" in text
    assert "b1+ | P" in text
    assert "a1+ | P" not in text


_GUI_MODULES = ("tkinter", "matplotlib.backends.backend_tkagg", "matplotlib.backends.backend_macosx", "matplotlib.backends._backend_tk")


def _static_payload() -> dict:
    observed = ObservedSpectrum(mz=[100.0, 150.0, 200.0], intensity=[10.0, 20.0, 5.0], precursor_charge=2)
    payload = build_spectrum_payload(observed, mock_predicted_spectrum("PEPTIDE", 2))
    payload["metrics"] = {"candidate": {"peptidoform": "PEPTIDE"}}
    return payload


def test_render_static_spectrum_selects_no_backend_and_keeps_rcparams(tmp_path):
    """In a fresh process: no GUI backend is loaded or even selected, and global rcParams stay as they were (#35).

    MCP tools run in worker threads, where GUI backends fail (macOS), and Tk may be broken (Windows runners).
    seaborn imports matplotlib.pyplot itself; that is harmless as long as no figure manager picks a backend.
    """
    import subprocess

    payload_path = tmp_path / "payload.json"
    payload_path.write_text(json.dumps(_static_payload()), encoding="utf-8")
    script = f"""
import json, sys
from pathlib import Path
import matplotlib
from proteomics_mcp.core.visualization import render_static_spectrum
payload = json.loads(Path(sys.argv[1]).read_text())
# rcParams["backend"] itself resolves the backend when read, so it is left out of the snapshot.
snapshot = lambda: {{key: repr(matplotlib.rcParams[key]) for key in matplotlib.rcParams if key != "backend"}}
import seaborn  # noqa: F401  imported by the renderer; importing it alone does not change rcParams
before = snapshot()
for view in ("mirror", "annotated", "plain"):
    for suffix in ("svg", "pdf", "png"):
        render_static_spectrum(payload, Path(sys.argv[2]) / f"{{view}}.{{suffix}}", view=view)
after = snapshot()
print(json.dumps({{
    "gui_modules": sorted(name for name in {_GUI_MODULES!r} if name in sys.modules),
    "backend": matplotlib.rcParams._get_backend_or_none(),
    "changed_rcparams": sorted(key for key in before if before[key] != after[key]),
}}))
"""
    env = {key: value for key, value in os.environ.items() if key != "MPLBACKEND"}
    completed = subprocess.run([sys.executable, "-c", script, str(payload_path), str(tmp_path)], capture_output=True, text=True, env=env)
    assert completed.returncode == 0, completed.stderr
    result = json.loads(completed.stdout.strip().splitlines()[-1])
    assert result == {"gui_modules": [], "backend": None, "changed_rcparams": []}
    assert len(list(tmp_path.glob("*.pdf"))) == 3 and len(list(tmp_path.glob("*.png"))) == 3


def test_render_static_spectrum_works_from_a_worker_thread(tmp_path):
    from concurrent.futures import ThreadPoolExecutor

    payload = _static_payload()
    with ThreadPoolExecutor(max_workers=1) as pool:
        rendered = pool.submit(render_static_spectrum, payload, tmp_path / "mirror.png", view="mirror").result()
    assert rendered.stat().st_size > 0


def test_render_annotated_observed_spectrum_supports_configurable_ion_series(monkeypatch, tmp_path):
    def fake_annotate(*_, **kwargs):
        assert kwargs["max_isotope"] == 2
        return {
            "annotations": ["b1+", "y1+", "a1+", ""],
            "annotated_peak_count": 3,
            "ion_type_counts": {"a": 1, "b": 1, "y": 1},
            "ion_types": kwargs["ion_types"],
            "total_theoretical_ions": 8,
        }

    monkeypatch.setattr(visualization, "annotate_observed_ions", fake_annotate)
    observed = ObservedSpectrum(mz=[100.0, 150.0, 200.0, 250.0], intensity=[10.0, 20.0, 30.0, 5.0], precursor_mz=300.0, precursor_charge=2)

    html = render_annotated_observed_spectrum_html(
        {"observed": observed.model_dump(), "metrics": {"candidate": {"peptidoform": "PEPTIDE"}}},
        tmp_path / "annotated.html",
        ion_types="abcxyz",
    )

    assert "Annotated observed spectrum" in html
    assert "Prediction Metadata" in html
    assert "Predicted sequence" in html
    assert "Predictor" not in html
    assert "Fragmentation method" in html
    assert "Isolation target m/z" in html
    assert "Precursor charge" in html
    assert "Spectrum USI" in html
    assert "Scan resolution" not in html
    assert "Spectrum Metadata" not in html
    assert "Observed Annotation" in html
    assert "Peptidoform" not in html
    assert "abcxyz" in html
    assert "Max isotope" not in html
    assert "3 / 8" in html
    assert "b-ions" in html
    assert "y-ions" in html
    assert "a-ions" in html
    assert 'class="ion-ladder-controls"' in html
    assert 'data-ion-type="b"' not in html
    assert 'data-ion-type="y"' not in html
    assert 'data-ion-type="a"' in html
    assert '"visible": false' in html
    assert "b1+" in html
    assert "Predicted spectrum" not in html


def test_render_mirror_spectrum_exposes_fragment_sequence_toggle(tmp_path):
    candidate = CandidatePSM(candidate_id="c1", source_engine="instanovo", peptidoform="PEPTIDE", precursor_charge=2, confidence=0.9)
    observed = ObservedSpectrum(mz=[100.0], intensity=[10.0], precursor_charge=2)
    predicted = PredictedSpectrum(
        peptidoform="PEPTIDE",
        precursor_charge=2,
        predictor_name="mock",
        fragments=[PredictedFragment(mz=100.0, intensity=1.0, annotation="b3+", ion_type="b", ordinal=3)],
    )
    result = SpectrumMetricResult(
        candidate=candidate,
        spectral_angle=0.0,
        cosine_similarity=0.0,
        pearson_correlation=0.0,
        xcorr=0.0,
        hyperscore=0.0,
        matched_ion_count=1,
        total_predicted_ions=1,
        matched_ion_fraction=1.0,
        explained_intensity_fraction=1.0,
        precursor_signal_fraction=0.0,
        fragment_mass_error_mean_ppm=0.0,
        fragment_mass_error_abs_mean_ppm=0.0,
        fragment_mass_error_mean_da=0.0,
        fragment_mass_error_abs_mean_da=0.0,
        precursor_mass_error_ppm=0.0,
        precursor_mass_error_da=0.0,
        matched_peaks=[{"observed_index": 0, "predicted_index": 0, "annotation": "b3+", "ion_type": "b"}],
    )

    html = render_spectrum_comparison_html(build_spectrum_payload(observed, predicted, result), tmp_path / "mirror.html")

    assert "Show fragment ion sequences" in html
    assert "formatSequenceLabel" in html
    assert "fragmentSequenceText" in html
    assert "PEP" in html


def test_render_annotated_spectrum_exposes_fragment_sequence_toggle(monkeypatch, tmp_path):
    def fake_annotate(*_, **kwargs):
        return {
            "annotations": ["b2+", "y2+"],
            "matches": [
                {"observed_index": 0, "annotation": "b2+", "ion_type": "b"},
                {"observed_index": 1, "annotation": "y2+", "ion_type": "y"},
            ],
            "annotated_peak_count": 2,
            "ion_type_counts": {"b": 1, "y": 1},
            "ion_types": kwargs["ion_types"],
            "total_theoretical_ions": 4,
        }

    monkeypatch.setattr(visualization, "annotate_observed_ions", fake_annotate)
    observed = ObservedSpectrum(mz=[100.0, 150.0], intensity=[10.0, 20.0], precursor_mz=300.0, precursor_charge=2)

    html = render_annotated_observed_spectrum_html(
        {"observed": observed.model_dump(), "metrics": {"candidate": {"peptidoform": "PEPTIDE"}}},
        tmp_path / "annotated_toggle.html",
        ion_types="by",
    )

    assert "Show fragment ion sequences" in html
    assert "formatSequenceLabel" in html
    assert "fragmentSequenceText" in html
    assert "PE" in html
    assert "DE" in html


def test_render_html_contains_metric_tiles_when_metrics_present(tmp_path):
    candidate = CandidatePSM(
        candidate_id="c1",
        source_engine="instanovo",
        peptidoform="PEPTIDE",
        confidence=0.9,
        raw_score=-0.1,
        raw_score_name="log_probability",
        next_beam=-0.5,
        next_beam_margin=0.4,
        token_log_probabilities=[-0.2, -0.4],
        token_log_probability_mean=-0.3,
        token_log_probability_min=-0.4,
        token_confidences=[0.8187307530779818, 0.6703200460356393],
        token_confidence_mean=0.7445253995568105,
        token_confidence_min=0.6703200460356393,
        token_confidence_min_position=2,
        token_confidence_min_token="E",
    )
    observed = ObservedSpectrum(
        mz=[100.0],
        intensity=[10.0],
        rt_seconds=125.0,
        metadata={
            "attributes": [
                {"accession": "MS:1000422", "name": "higher energy beam-type collision-induced dissociation"},
                {"accession": "MS:1000045", "name": "collision energy", "value": 30, "unitName": "electronvolt"},
                {"accession": "MS:1000024", "name": "resolving power", "value": 120000},
                {"accession": "MS:1000463", "name": "instrument", "value": "Orbitrap Fusion Lumos"},
                {"accession": "MS:1000484", "name": "orbitrap"},
            ]
        },
    )
    predicted = PredictedSpectrum(
        peptidoform="PEPTIDE",
        precursor_charge=2,
        predictor_name="mock",
        fragments=[PredictedFragment(mz=100.0, intensity=1.0, annotation="b1+", ion_type="b", ordinal=1)],
    )
    result = SpectrumMetricResult(
        candidate=candidate,
        spectral_angle=0.75,
        cosine_similarity=0.8,
        pearson_correlation=0.7,
        xcorr=10.0,
        hyperscore=4.2,
        matched_ion_count=1,
        total_predicted_ions=2,
        matched_ion_fraction=0.5,
        explained_intensity_fraction=0.6,
        precursor_signal_fraction=0.1,
        fragment_mass_error_mean_ppm=1.0,
        fragment_mass_error_abs_mean_ppm=1.2,
        fragment_mass_error_mean_da=0.001,
        fragment_mass_error_abs_mean_da=0.002,
        precursor_mass_error_ppm=-2.0,
        precursor_mass_error_da=-0.001,
        matched_peaks=[],
        metric_profile="legacy_v1",
        predictor_metadata={},
        annotation_summary={"annotated_peak_count": 6, "ion_types": "abcxyz", "ion_type_counts": {"a": 1, "b": 2, "y": 3}},
    )
    payload = build_spectrum_payload(observed, predicted, result)
    output = tmp_path / "plot.html"

    html = render_spectrum_comparison_html(payload, output)

    assert 'id="metrics-panel"' in html
    assert "Match Quality" in html
    assert "Ion Evidence" in html
    assert "Mass Error" in html
    assert "Candidate" in html
    assert "Prediction Metadata" in html
    assert "Predicted sequence" in html
    assert "Fragmentation method" in html
    assert "Isolation target m/z" in html
    assert "Precursor charge" in html
    assert "Spectrum USI" in html
    assert "metadata-usi" not in html
    assert "word-break: break-word" in html
    assert "Retention time" in html
    assert "2.08 min" in html
    assert "Collision energy" in html
    assert "30 electronvolt" in html
    assert "Scan resolution" in html
    assert "120000" in html
    assert "Instrument" in html
    assert "Orbitrap Fusion Lumos" in html
    assert "Detector" in html
    assert "orbitrap" in html
    assert "Spectral angle" in html
    assert "spectrum similarity" in html
    assert "higher is better" not in html
    assert "rank-supporting" not in html
    assert "carryover window" not in html
    assert "XCorr" in html and "Comet" in html
    assert "cross-correlation-like" not in html
    assert "Hyperscore" in html and "X! Tandem" in html
    assert "Matched ions" in html
    assert "1 / 2" in html
    assert "Annotated peaks" not in html
    assert "Observed ion series" in html
    assert "a:1, b:2, y:3" in html
    assert "90.0%" in html
    assert "Next beam" in html
    assert "Next beam margin" in html
    assert "Next score" not in html
    assert "0.400" in html
    assert "67.0%" in html
    assert "60.0%" in html
    assert "instanovo" in html


def test_render_spectra_batch_tool_writes_parallel_category_outputs(tmp_path):
    observed = ObservedSpectrum(mz=[100.0, 150.0], intensity=[10.0, 25.0], precursor_mz=400.0, precursor_charge=2)
    predicted = mock_predicted_spectrum("PEPTIDE", 2)
    payload = build_spectrum_payload(observed, predicted)

    result = render_spectra_batch_tool(
        [
            {"name": "scan_a", "payload": payload},
            {"name": "scan_b", "payload": payload, "annotated_options": {"peptidoform": "PEPTIDE", "ion_types": "by"}},
        ],
        str(tmp_path / "batch"),
        views=["comparison", "observed", "annotated"],
        max_workers=2,
    )

    assert result["items_requested"] == 2
    assert result["items_per_view"] == {"comparison": 2, "observed": 2, "annotated": 2}
    assert result["failures"] == []
    assert Path(result["status_path"]).exists()
    for view in ("comparison", "observed", "annotated"):
        for item in result["results"][view]:
            assert (tmp_path / "batch" / view / f'{item["output_stem"]}.html').exists()


def test_render_spectra_batch_tool_accepts_input_path(tmp_path):
    observed = ObservedSpectrum(mz=[100.0], intensity=[10.0], precursor_mz=400.0, precursor_charge=2)
    predicted = mock_predicted_spectrum("PEPTIDE", 2)
    payload = build_spectrum_payload(observed, predicted)
    input_path = tmp_path / "batch_items.json"
    input_path.write_text(json.dumps({"items": [{"name": "scan_a", "payload": payload}], "views": ["observed"]}), encoding="utf-8")

    result = render_spectra_batch_tool(
        input_path=str(input_path),
        output_dir=str(tmp_path / "batch_out"),
    )

    assert result["input_path"] == str(input_path)
    assert result["views"] == ["observed"]
    assert result["items_per_view"] == {"observed": 1}
    assert (tmp_path / "batch_out" / "observed" / "scan_a.html").exists()


@pytest.mark.parametrize("file_name", ["items.json", "items.json.gz", "items.jsonl", "items.ndjson", "items.jsonl.gz"])
def test_render_spectra_batch_tool_reads_json_json_lines_and_gzip(tmp_path, file_name):
    """§2.8 of the manuscript: a file-backed JSON, JSON Lines, or gzip manifest (#45)."""
    import gzip

    payload = build_spectrum_payload(ObservedSpectrum(mz=[100.0], intensity=[10.0], precursor_mz=400.0, precursor_charge=2),
                                     mock_predicted_spectrum("PEPTIDE", 2))
    items = [{"name": "scan_a", "payload": payload}, {"name": "scan_b", "payload": payload}]
    if ".jsonl" in file_name or ".ndjson" in file_name:
        text = "\n".join(json.dumps(item) for item in items) + "\n\n"
    else:
        text = json.dumps({"items": items})
    input_path = tmp_path / file_name
    if file_name.endswith(".gz"):
        with gzip.open(input_path, "wt", encoding="utf-8") as handle:
            handle.write(text)
    else:
        input_path.write_text(text, encoding="utf-8")

    result = render_spectra_batch_tool(input_path=str(input_path), validate_only=True)

    assert (result["items_requested"], result["valid_items"], result["invalid_items"]) == (2, 2, 0)


def test_render_spectra_batch_tool_names_the_bad_json_lines_line(tmp_path):
    input_path = tmp_path / "items.jsonl"
    input_path.write_text('{"name": "ok", "payload": {}}\n{not json\n', encoding="utf-8")
    with pytest.raises(ValueError, match=r"items\.jsonl, line 2: not valid JSON"):
        render_spectra_batch_tool(input_path=str(input_path), validate_only=True)


def test_render_spectra_batch_tool_validate_only_reports_schema_failures(tmp_path):
    input_path = tmp_path / "invalid_batch_items.json"
    input_path.write_text(json.dumps({"items": [{"name": "bad_item"}], "views": ["comparison"]}), encoding="utf-8")

    result = render_spectra_batch_tool(
        input_path=str(input_path),
        validate_only=True,
    )

    assert result["format"] == "validation"
    assert result["items_requested"] == 1
    assert result["valid_items"] == 0
    assert result["invalid_items"] == 1
    assert "payload" in result["failures"][0]["error"]


def test_render_html_falls_back_to_precursor_target_metadata(tmp_path):
    candidate = CandidatePSM(
        candidate_id="c1",
        source_engine="instanovo",
        peptidoform="PEPTIDE",
        precursor_charge=2,
        confidence=0.9,
    )
    observed = ObservedSpectrum(
        mz=[100.0],
        intensity=[10.0],
        precursor_charge=2,
        metadata={"attributes": [{"accession": "MS:1000827", "name": "isolation window target m/z", "value": 400.0}]},
    )
    predicted = PredictedSpectrum(
        peptidoform="PEPTIDE",
        precursor_charge=2,
        predictor_name="mock",
        fragments=[PredictedFragment(mz=100.0, intensity=1.0, annotation="b1+", ion_type="b", ordinal=1)],
    )
    result = SpectrumMetricResult(
        candidate=candidate,
        spectral_angle=0.75,
        cosine_similarity=0.8,
        pearson_correlation=0.7,
        xcorr=10.0,
        hyperscore=4.2,
        matched_ion_count=1,
        total_predicted_ions=2,
        matched_ion_fraction=0.5,
        explained_intensity_fraction=0.6,
        precursor_signal_fraction=0.1,
        fragment_mass_error_mean_ppm=1.0,
        fragment_mass_error_abs_mean_ppm=1.2,
        fragment_mass_error_mean_da=0.001,
        fragment_mass_error_abs_mean_da=0.002,
        precursor_mass_error_ppm=None,
        precursor_mass_error_da=None,
        matched_peaks=[],
        metric_profile="legacy_v1",
        predictor_metadata={},
    )
    html = render_spectrum_comparison_html(build_spectrum_payload(observed, predicted, result), tmp_path / "plot.html")

    assert "Isolation target m/z" in html
    assert "400.00000" in html
    assert "Precursor charge" in html
    assert ">2</div>" in html
    assert "Precursor ppm" in html
    assert "Precursor Da" in html
    assert "target minus theoretical" in html


def test_spectrum_html_escapes_untrusted_strings(tmp_path):
    script_breakout = "</script><script>alert(1)</script>"
    img_onerror = '<img src=x onerror="alert(2)">'
    observed = ObservedSpectrum(
        mz=[100.0, 200.0],
        intensity=[10.0, 5.0],
        spectrum_id=script_breakout,
        source=img_onerror,
        metadata={"attributes": [{"accession": "MS:1000463", "name": "instrument", "value": script_breakout}]},
    )
    predicted = mock_predicted_spectrum("PEPTIDE", 2)
    candidate = CandidatePSM(candidate_id=img_onerror, source_engine="test", peptidoform="PEPTIDE", precursor_charge=2, experiment_name=script_breakout, spectrum_id=img_onerror)
    result = score_candidate_spectrum(candidate=candidate, observed=observed, predicted=predicted)
    payload = build_spectrum_payload(observed, predicted, result)

    pages = [
        render_spectrum_comparison_html(payload, tmp_path / "comparison.html"),
        render_observed_spectrum_html(observed.model_dump(), tmp_path / "observed.html"),
        render_annotated_observed_spectrum_html(payload, tmp_path / "annotated.html", peptidoform="PEPTIDE"),
    ]
    for html in pages:
        assert script_breakout not in html
        assert "<script>alert(1)" not in html
        assert "<img src=x" not in html
    assert any("\\u003c/script\\u003e" in html or "&lt;/script&gt;" in html for html in pages)


def test_script_json_round_trips_and_cannot_close_the_script_element():
    from proteomics_mcp.core.html_safety import to_script_json

    value = {"run": "</script><!-- &   ", "n": [1, 2.5, None]}
    embedded = to_script_json(value)
    assert not any(character in embedded for character in "<>&  ")
    assert json.loads(embedded) == value
