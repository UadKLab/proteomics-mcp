from __future__ import annotations

import math

import numpy as np
import pytest

from proteomics_mcp.adapters import modifications
from proteomics_mcp.config import load_config
from proteomics_mcp.core.acquisition import acquisition_metadata_summary
from proteomics_mcp.core.scoring import (
    match_predicted_to_observed,
    precursor_isotope_corrected_errors,
    precursor_mass_errors,
    score_candidate_spectrum,
)
from proteomics_mcp.models.schemas import CandidatePSM, ObservedSpectrum, PredictedFragment, PredictedSpectrum


def test_match_uses_closest_peak_within_da_tolerance():
    observed = ObservedSpectrum(mz=[99.99, 100.01, 100.015], intensity=[10, 50, 100])
    fragments = [PredictedFragment(mz=100.0, intensity=1.0, annotation="b1+", ion_type="b", ordinal=1)]

    [match] = match_predicted_to_observed(observed, fragments, tolerance=0.02, tolerance_unit="Da")

    assert match.observed_mz == 100.01
    assert match.observed_intensity == 50


def test_score_candidate_spectrum_returns_broad_metrics():
    candidate = CandidatePSM(candidate_id="c1", source_engine="test", peptidoform="PEPTIDE", precursor_charge=2)
    observed = ObservedSpectrum(mz=[100.0, 200.0, 300.0], intensity=[10.0, 20.0, 30.0], precursor_mz=300.0, precursor_charge=2)
    predicted = PredictedSpectrum(
        peptidoform="PEPTIDE",
        precursor_charge=2,
        predictor_name="mock",
        fragments=[
            PredictedFragment(mz=100.0, intensity=0.5, annotation="b1+", ion_type="b", ordinal=1),
            PredictedFragment(mz=200.0, intensity=1.0, annotation="y1+", ion_type="y", ordinal=1),
        ],
    )

    result = score_candidate_spectrum(candidate=candidate, observed=observed, predicted=predicted)

    assert result.metric_profile == "v2"
    assert result.matched_ion_count == 2
    assert result.total_predicted_ions == 2
    assert result.matched_ion_fraction == 1.0
    assert result.spectral_angle is not None
    assert result.cosine_similarity is not None
    assert result.xcorr is not None
    # X! Tandem rejects a spectrum with fewer than 15 peaks after conditioning, so there is no hyperscore here
    assert result.hyperscore is None
    assert result.xcorr_like is None and result.hyperscore_like is None
    assert result.precursor_signal_fraction == 0.5
    assert result.precursor_mass_error_ppm is not None
    assert result.annotation_summary["engine"] == "proteomics_mcp_terminal_ion_annotator"
    assert "ion_type_counts" in result.annotation_summary


# Reference masses, independent of the package: Unimod monoisotopic residue masses, water and proton.
RESIDUE = {"P": 97.05276384, "E": 129.04259309, "T": 101.04767846, "I": 113.08406398, "D": 115.02694303, "C": 103.00918448, "K": 128.09496302, "Q": 128.05857754, "S": 87.03202841}
WATER = 18.0105646863
PROTON = 1.00727646688
NEUTRON = 1.00335484


def reference_mz(sequence: str, charge: int, delta: float = 0.0) -> float:
    return (sum(RESIDUE[aa] for aa in sequence) + WATER + delta + charge * PROTON) / charge


@pytest.fixture
def offline_unimod(monkeypatch):
    """No Unimod catalogue download: only the built-in modification table resolves, and nothing cached online."""
    monkeypatch.setattr(modifications, "_load_unimod_catalog", lambda: None)
    modifications.unimod_mass.cache_clear()
    yield
    modifications.unimod_mass.cache_clear()


def test_precursor_mass_error_is_zero_for_theoretical_mz():
    ppm, da = precursor_mass_errors("PEPTIDE", 2, reference_mz("PEPTIDE", 2))

    assert ppm is not None
    assert da is not None
    assert abs(ppm) < 1e-3
    assert abs(da) < 1e-6


@pytest.mark.parametrize(
    ("peptidoform", "sequence", "delta"),
    [
        ("PEPTC[UNIMOD:4]K", "PEPTCK", 57.021464),
        ("PEPTC[+57.021464]K", "PEPTCK", 57.021464),
        ("PEPTC[Carbamidomethyl]K", "PEPTCK", 57.021464),
        ("Q[UNIMOD:28]PEPTCK", "QPEPTCK", -17.026549),
        ("[UNIMOD:1]-PEPTIDE", "PEPTIDE", 42.010565),
        ("[UNIMOD:5]-PEPTIDE", "PEPTIDE", 43.005814),
        ("PEPS[UNIMOD:21]K", "PEPSK", 79.966331),
        ("[UNIMOD:1]-PEPS[UNIMOD:21]K-[+0.984016]", "PEPSK", 42.010565 + 79.966331 + 0.984016),
    ],
)
def test_precursor_mass_error_includes_modifications(offline_unimod, peptidoform, sequence, delta):
    # Before #73, these were off by up to tens of Da: pyOpenMS knew few modifications and dropped or misread the rest.
    for charge in (1, 2, 3):
        ppm, _ = precursor_mass_errors(peptidoform, charge, reference_mz(sequence, charge, delta))
        assert ppm is not None
        assert abs(ppm) < 0.01, (peptidoform, charge, ppm)


@pytest.mark.parametrize("peptidoform", ["[UNIMOD:999999]-PEPTIDE", "PEPT[NotAModification]IDE", "(+42.01)PEPTIDE", "PEPXIDE"])
def test_precursor_mass_error_is_empty_when_a_modification_is_not_understood(offline_unimod, peptidoform):
    assert precursor_mass_errors(peptidoform, 2, reference_mz("PEPTIDE", 2)) == (None, None)
    assert precursor_isotope_corrected_errors(peptidoform, 2, reference_mz("PEPTIDE", 2)) == (None, None, None)


# InstaNovo 1.3.0's vocabulary, as its residue file (configs/residues/v1.3.0.yaml) gives it: selenocysteine and every
# modified residue and N-terminal modification, with the residue's mass included.
INSTANOVO_1_3_VOCABULARY = {
    "U": 150.953634, "[UNIMOD:1]": 42.010565, "[UNIMOD:4]": 57.021464, "[UNIMOD:5]": 43.005814,
    "[UNIMOD:5][UNIMOD:385]": 25.979265, "[UNIMOD:6]": 58.005479, "[UNIMOD:122]": 27.994915,
    "[UNIMOD:141]": 41.026549, "[UNIMOD:214]": 144.102063, "[UNIMOD:254]": 26.01565, "[UNIMOD:256]": 40.0313,
    "[UNIMOD:385]": -17.026549, "[UNIMOD:403]": -15.010899, "[UNIMOD:737]": 229.162932, "[UNIMOD:1009]": 12.0,
    "[UNIMOD:2016]": 304.207146, "S[UNIMOD:5]": 130.037842, "S[UNIMOD:21]": 166.998359, "S[UNIMOD:122]": 115.026943,
    "S[UNIMOD:385]": 70.005479, "S[UNIMOD:737]": 316.194960, "P[UNIMOD:35]": 113.047679, "T[UNIMOD:21]": 181.014001,
    "T[UNIMOD:23]": 83.037105, "T[UNIMOD:385]": 84.021121, "C[UNIMOD:4]": 160.030649, "C[UNIMOD:26]": 143.0041,
    "C[UNIMOD:55]": 408.077341, "C[UNIMOD:303]": 179.00747, "C[UNIMOD:312]": 222.013284, "C[UNIMOD:368]": 69.021464,
    "C[UNIMOD:382]": 70.00548, "C[UNIMOD:893]": 312.02722, "N[UNIMOD:7]": 115.026943, "N[UNIMOD:43]": 317.122300,
    "N[UNIMOD:170]": 117.031188, "N[UNIMOD:385]": 97.016378, "D[UNIMOD:23]": 97.016378, "D[UNIMOD:1870]": 167.938407,
    "Q[UNIMOD:7]": 129.042594, "Q[UNIMOD:28]": 111.032029, "K[UNIMOD:1]": 170.105528, "K[UNIMOD:3]": 354.172561,
    "K[UNIMOD:5]": 171.100777, "K[UNIMOD:34]": 142.110613, "K[UNIMOD:36]": 156.126263, "K[UNIMOD:37]": 170.141913,
    "K[UNIMOD:58]": 184.121178, "K[UNIMOD:64]": 228.111007, "K[UNIMOD:121]": 242.137890, "K[UNIMOD:122]": 156.089878,
    "K[UNIMOD:214]": 272.197026, "K[UNIMOD:259]": 136.109162, "K[UNIMOD:481]": 132.120070,
    "K[UNIMOD:737]": 357.257895, "K[UNIMOD:747]": 214.095357, "K[UNIMOD:1289]": 198.136828,
    "K[UNIMOD:1363]": 196.121178, "K[UNIMOD:2016]": 432.302109, "E[UNIMOD:4]": 186.064057, "E[UNIMOD:27]": 111.032028,
    "E[UNIMOD:34]": 143.058243, "E[UNIMOD:299]": 173.032422, "E[UNIMOD:1870]": 181.954057, "M[UNIMOD:4]": 188.061949,
    "M[UNIMOD:5]": 174.046299, "M[UNIMOD:35]": 147.035400, "M[UNIMOD:766]": 42.010565, "H[UNIMOD:4]": 194.080376,
    "R[UNIMOD:7]": 157.085127, "R[UNIMOD:34]": 170.116761, "R[UNIMOD:36]": 184.132411, "R[UNIMOD:188]": 162.121240,
    "R[UNIMOD:267]": 166.109380, "Y[UNIMOD:21]": 243.02966, "Y[UNIMOD:35]": 179.058244, "Y[UNIMOD:275]": 192.053493,
    "W[UNIMOD:35]": 202.074228, "W[UNIMOD:351]": 190.074228, "W[UNIMOD:425]": 218.069142,
}


@pytest.mark.parametrize(("token", "mass"), INSTANOVO_1_3_VOCABULARY.items())
def test_precursor_mass_error_for_every_instanovo_1_3_residue(offline_unimod, token, mass):
    # Every InstaNovo 1.3 prediction gets a precursor mass error without the Unimod catalogue.
    peptidoform = f"{token}-PEK" if token.startswith("[") else f"P{token}K"
    sequence = "PEK" if token.startswith("[") else "PK"
    ppm, _ = precursor_mass_errors(peptidoform, 2, reference_mz(sequence, 2, mass))
    assert ppm is not None, peptidoform
    assert abs(ppm) < 0.1, (peptidoform, ppm)


# +3 as search engines accept it: 326 FragPipe PSMs of the manuscript supplement
@pytest.mark.parametrize(("isotope", "charge"), [(0, 2), (1, 2), (2, 2), (1, 3), (3, 2), (3, 4)])
def test_isotope_corrected_precursor_error(isotope, charge):
    observed_mz = reference_mz("PEPTIDE", charge) + isotope * NEUTRON / charge + 2e-6 * reference_mz("PEPTIDE", charge)

    raw_ppm, _ = precursor_mass_errors("PEPTIDE", charge, observed_mz)
    found, corrected_ppm, corrected_da = precursor_isotope_corrected_errors("PEPTIDE", charge, observed_mz)

    assert found == isotope
    assert corrected_ppm == pytest.approx(2.0, abs=0.01)
    assert corrected_da == pytest.approx(2e-6 * reference_mz("PEPTIDE", charge), rel=0.01)
    if isotope:
        assert raw_ppm > 500


def test_score_candidate_reports_isotope_corrected_precursor_error():
    candidate = CandidatePSM(candidate_id="c1", source_engine="test", peptidoform="PEPTIDE", precursor_charge=2)
    observed = ObservedSpectrum(mz=[100.0], intensity=[10.0], precursor_charge=2)
    predicted = PredictedSpectrum(
        peptidoform="PEPTIDE",
        precursor_charge=2,
        predictor_name="mock",
        fragments=[PredictedFragment(mz=100.0, intensity=1.0, annotation="b1+", ion_type="b", ordinal=1)],
    )
    candidate.precursor_mz = reference_mz("PEPTIDE", 2) + NEUTRON / 2

    result = score_candidate_spectrum(candidate=candidate, observed=observed, predicted=predicted, use_observed_annotation=False)

    assert result.precursor_mass_error_ppm == pytest.approx(NEUTRON / 2 / reference_mz("PEPTIDE", 2) * 1e6, rel=1e-4)
    assert result.precursor_isotope_error == 1
    assert abs(result.precursor_mass_error_corrected_ppm) < 1e-3


def test_precursor_error_is_the_spectrums_and_the_engines_is_reported_apart():
    # an engine reports a recalibrated precursor m/z: 2 ppm here, against 5 ppm in the spectrum (#179)
    theoretical_mz = reference_mz("PEPTIDE", 2)
    candidate = CandidatePSM(candidate_id="c1", source_engine="maxquant", peptidoform="PEPTIDE", precursor_charge=2,
                             precursor_mz=theoretical_mz * (1 + 2e-6))
    observed = ObservedSpectrum(mz=[100.0], intensity=[10.0], precursor_mz=theoretical_mz * (1 + 5e-6), precursor_charge=2)
    predicted = PredictedSpectrum(
        peptidoform="PEPTIDE",
        precursor_charge=2,
        predictor_name="mock",
        fragments=[PredictedFragment(mz=100.0, intensity=1.0, annotation="b1+", ion_type="b", ordinal=1)],
    )

    result = score_candidate_spectrum(candidate=candidate, observed=observed, predicted=predicted, use_observed_annotation=False)

    assert result.precursor_mass_error_ppm == pytest.approx(5.0, abs=1e-3)
    assert result.precursor_mass_error_corrected_ppm == pytest.approx(5.0, abs=1e-3)
    assert result.engine_precursor_isotope_error == 0
    assert result.engine_precursor_mass_error_ppm == pytest.approx(2.0, abs=1e-3)


def test_score_candidate_uses_precursor_target_metadata_for_precursor_error():
    theoretical_mz = reference_mz("PEPTIDE", 2)
    candidate = CandidatePSM(candidate_id="c1", source_engine="test", peptidoform="PEPTIDE", precursor_charge=2)
    observed = ObservedSpectrum(
        mz=[100.0],
        intensity=[10.0],
        precursor_charge=2,
        metadata={"attributes": [{"accession": "MS:1000827", "name": "isolation window target m/z", "value": theoretical_mz}]},
    )
    predicted = PredictedSpectrum(
        peptidoform="PEPTIDE",
        precursor_charge=2,
        predictor_name="mock",
        fragments=[PredictedFragment(mz=100.0, intensity=1.0, annotation="b1+", ion_type="b", ordinal=1)],
    )

    result = score_candidate_spectrum(candidate=candidate, observed=observed, predicted=predicted)

    assert result.precursor_mass_error_ppm is not None
    assert result.precursor_mass_error_da is not None
    assert abs(result.precursor_mass_error_ppm) < 1e-3
    assert abs(result.precursor_mass_error_da) < 1e-6


def test_acquisition_separates_instrument_model_from_detector_type():
    observed = ObservedSpectrum(
        mz=[100.0],
        intensity=[10.0],
        metadata={
            "attributes": [
                {"accession": "MS:1000463", "name": "instrument", "value": "Orbitrap Fusion Lumos"},
                {"accession": "MS:1000484", "name": "orbitrap"},
            ]
        },
    )

    summary = acquisition_metadata_summary(observed)

    assert summary["instrument_model"] == "Orbitrap Fusion Lumos"
    assert summary["detector_type"] == "orbitrap"


def test_acquisition_does_not_treat_instrument_model_as_detector_type():
    observed = ObservedSpectrum(
        mz=[100.0],
        intensity=[10.0],
        metadata={"attributes": [{"accession": "MS:1002732", "name": "Orbitrap Fusion Lumos"}]},
    )

    summary = acquisition_metadata_summary(observed)

    assert summary["instrument_model"] == "Orbitrap Fusion Lumos"
    assert summary["detector_type"] is None


def _ten_y_ions() -> PredictedSpectrum:
    fragments = [
        PredictedFragment(mz=100.0 + 100.0 * i, intensity=1.0, annotation=f"y{i}+", ion_type="y", ordinal=i) for i in range(1, 11)
    ]
    return PredictedSpectrum(peptidoform="PEPTIDEK", precursor_charge=2, predictor_name="mock", fragments=fragments)


def _score(observed: ObservedSpectrum, predicted: PredictedSpectrum, metric_profile: str):
    candidate = CandidatePSM(candidate_id="c1", source_engine="test", peptidoform="PEPTIDEK", precursor_charge=2)
    return score_candidate_spectrum(
        candidate=candidate, observed=observed, predicted=predicted, metric_profile=metric_profile, use_observed_annotation=False
    )


def test_similarity_counts_unmatched_predicted_ions_as_zero():
    # One of ten equally intense predicted ions matches a peak (#72).
    observed = ObservedSpectrum(mz=[200.0], intensity=[50.0])

    result = _score(observed, _ten_y_ions(), "v2")

    assert result.matched_ion_count == 1
    assert result.cosine_similarity == pytest.approx(1 / math.sqrt(10))
    assert result.spectral_angle == pytest.approx(1 - 2 * math.acos(1 / math.sqrt(10)) / math.pi)
    assert result.spectral_angle < 0.25


def test_pearson_includes_unmatched_predicted_ions():
    predicted = _ten_y_ions()
    for i, fragment in enumerate(predicted.fragments, start=1):
        fragment.intensity = float(i)
    observed = ObservedSpectrum(mz=[1000.0, 1100.0], intensity=[40.0, 50.0])

    result = _score(observed, predicted, "v2")

    expected = np.corrcoef([0.0] * 8 + [40.0, 50.0], [float(i) for i in range(1, 11)])[0, 1]
    assert result.pearson_correlation == pytest.approx(expected)
    assert _score(observed, predicted, "legacy_v1").pearson_correlation == pytest.approx(1.0)


def test_legacy_v1_profile_compares_matched_ions_only():
    observed = ObservedSpectrum(mz=[200.0], intensity=[50.0])

    result = _score(observed, _ten_y_ions(), "legacy_v1")

    assert result.metric_profile == "legacy_v1"
    assert result.spectral_angle == pytest.approx(1.0)
    assert result.cosine_similarity == pytest.approx(1.0)


def test_similarity_is_one_when_every_predicted_ion_matches_in_proportion():
    observed = ObservedSpectrum(mz=[100.0 + 100.0 * i for i in range(1, 11)], intensity=[7.0] * 10)

    for profile in ("v2", "legacy_v1"):
        result = _score(observed, _ten_y_ions(), profile)
        assert result.spectral_angle == pytest.approx(1.0)
        assert result.cosine_similarity == pytest.approx(1.0)


def test_similarity_without_matches_is_zero():
    observed = ObservedSpectrum(mz=[55.0], intensity=[50.0])

    result = _score(observed, _ten_y_ions(), "v2")

    assert result.matched_ion_count == 0
    assert result.spectral_angle == 0.0
    assert result.cosine_similarity == 0.0
    assert result.pearson_correlation is None


def test_unknown_metric_profile_is_rejected():
    with pytest.raises(ValueError, match="metric_profile"):
        load_config(overrides={"metric_profile": "v3"})
    with pytest.raises(ValueError, match="metric_profile"):
        _score(ObservedSpectrum(mz=[200.0], intensity=[50.0]), _ten_y_ions(), "v3")


def test_default_metric_profile_is_v2():
    assert load_config().metric_profile == "v2"


def _two_fragments(b_mz: float, y_mz: float) -> PredictedSpectrum:
    return PredictedSpectrum(
        peptidoform="PEPTIDEK",
        precursor_charge=2,
        predictor_name="mock",
        fragments=[
            PredictedFragment(mz=b_mz, intensity=1.0, annotation="b4+", ion_type="b", ordinal=4),
            PredictedFragment(mz=y_mz, intensity=0.5, annotation="y8++", ion_type="y", ordinal=8, charge=2),
        ],
    )


def test_one_peak_explains_at_most_one_predicted_ion():
    # Two predicted ions within tolerance of a single peak (#74).
    observed = ObservedSpectrum(mz=[500.01], intensity=[100.0])

    result = _score(observed, _two_fragments(500.00, 500.02), "v2")

    assert result.matched_ion_count == 1
    assert result.explained_intensity_fraction == pytest.approx(1.0)
    assert len({m.observed_index for m in result.matched_peaks}) == len(result.matched_peaks)


def test_legacy_v1_matches_a_peak_to_every_ion_in_tolerance():
    observed = ObservedSpectrum(mz=[500.01], intensity=[100.0])

    result = _score(observed, _two_fragments(500.00, 500.02), "legacy_v1")

    assert result.matched_ion_count == 2
    assert result.explained_intensity_fraction == pytest.approx(2.0)


def test_competing_ion_takes_its_next_closest_unclaimed_peak():
    observed = ObservedSpectrum(mz=[500.01, 500.04], intensity=[100.0, 30.0])

    matches = match_predicted_to_observed(observed, _two_fragments(500.00, 500.012).fragments, tolerance=0.05)

    by_annotation = {m.annotation: m.observed_mz for m in matches}
    assert by_annotation == {"y8++": 500.01, "b4+": 500.04}


def test_one_to_one_matching_keeps_nearest_peaks_without_competition():
    observed = ObservedSpectrum(mz=[300.0, 300.02, 600.0], intensity=[10.0, 50.0, 20.0])
    fragments = _two_fragments(300.01, 600.01).fragments

    one_to_one = match_predicted_to_observed(observed, fragments, tolerance=0.05)
    nearest = match_predicted_to_observed(observed, fragments, tolerance=0.05, one_to_one=False)

    assert [(m.annotation, m.observed_index) for m in one_to_one] == [(m.annotation, m.observed_index) for m in nearest]


def _with_near_absent_ion() -> PredictedSpectrum:
    # y2 is predicted to be absent (1e-5 of the base peak), as predictors report for most possible ions.
    return PredictedSpectrum(
        peptidoform="PEPTIDEK",
        precursor_charge=2,
        predictor_name="mock",
        fragments=[
            PredictedFragment(mz=200.0, intensity=1.0, annotation="y1+", ion_type="y", ordinal=1),
            PredictedFragment(mz=300.0, intensity=1e-5, annotation="y2+", ion_type="y", ordinal=2),
            PredictedFragment(mz=400.0, intensity=0.5, annotation="y3+", ion_type="y", ordinal=3),
        ],
    )


def test_near_absent_predicted_ions_are_not_scored():
    # The noise peak at 300.0 would otherwise count as a matched ion and as explained intensity (#83).
    observed = ObservedSpectrum(mz=[200.0, 300.0, 400.0], intensity=[100.0, 40.0, 50.0])

    result = _score(observed, _with_near_absent_ion(), "v2")

    assert result.total_predicted_ions == 2
    assert result.matched_ion_count == 2
    assert result.explained_intensity_fraction == pytest.approx(150.0 / 190.0)
    # matched peaks still index the full predicted spectrum, which renderers draw
    assert sorted(m.predicted_index for m in result.matched_peaks) == [0, 2]
    assert result.annotation_settings["min_predicted_intensity"] == 0.001


def test_legacy_v1_scores_every_predicted_ion():
    observed = ObservedSpectrum(mz=[200.0, 300.0, 400.0], intensity=[100.0, 40.0, 50.0])

    result = _score(observed, _with_near_absent_ion(), "legacy_v1")

    assert result.total_predicted_ions == 3
    assert result.matched_ion_count == 3
    assert result.explained_intensity_fraction == pytest.approx(1.0)


def test_min_predicted_intensity_zero_scores_every_ion():
    observed = ObservedSpectrum(mz=[200.0, 300.0, 400.0], intensity=[100.0, 40.0, 50.0])
    candidate = CandidatePSM(candidate_id="c1", source_engine="test", peptidoform="PEPTIDEK", precursor_charge=2)

    result = score_candidate_spectrum(
        candidate=candidate, observed=observed, predicted=_with_near_absent_ion(), min_predicted_intensity=0.0, use_observed_annotation=False
    )

    assert result.total_predicted_ions == 3


@pytest.mark.parametrize("value", [-0.1, 1.0, 2.0])
def test_min_predicted_intensity_must_be_a_fraction(value):
    with pytest.raises(ValueError, match="min_predicted_intensity"):
        load_config(overrides={"min_predicted_intensity": value})


@pytest.mark.parametrize("intensity", [0.0, -0.01, float("nan")])
def test_v2_never_scores_fragments_without_predicted_signal(intensity):
    observed = ObservedSpectrum(mz=[200.0, 300.0, 400.0], intensity=[100.0, 40.0, 50.0])
    predicted = _with_near_absent_ion()
    predicted.fragments[1].intensity = intensity
    candidate = CandidatePSM(candidate_id="c1", source_engine="test", peptidoform="PEPTIDEK", precursor_charge=2)

    result = score_candidate_spectrum(
        candidate=candidate, observed=observed, predicted=predicted, min_predicted_intensity=0.0, use_observed_annotation=False
    )

    assert result.total_predicted_ions == 2


def test_legacy_v1_scores_zero_intensity_koina_fragments_as_0_1_10(monkeypatch, tmp_path):
    # The Koina parser keeps zero-intensity fragments, as 0.1.10 did, so legacy_v1 reproduces 0.1.10 for Koina too.
    import json

    from proteomics_mcp.predictors import koina

    class _Response:
        def __init__(self, payload):
            self._payload = payload

        def read(self):
            return json.dumps(self._payload).encode("utf-8")

        def __enter__(self):
            return self

        def __exit__(self, *args):
            return None

    def fake_urlopen(req, timeout):
        if req.data is None:
            return _Response(
                {
                    "name": "Prosit_2020_intensity_HCD",
                    "inputs": [
                        {"name": "peptide_sequences", "datatype": "BYTES", "shape": [-1, -1]},
                        {"name": "precursor_charges", "datatype": "INT32", "shape": [-1, 1]},
                        {"name": "collision_energies", "datatype": "FP32", "shape": [-1, 1]},
                    ],
                }
            )
        return _Response(
            {
                "model_version": "1",
                "outputs": [
                    {"name": "mz", "shape": [1, 3], "data": [200.0, 300.0, 400.0]},
                    {"name": "intensities", "shape": [1, 3], "data": [1.0, 0.0, 0.5]},
                    {"name": "annotation", "shape": [1, 3], "data": ["y1+1", "y2+1", "y3+1"]},
                ],
            }
        )

    monkeypatch.setattr(koina, "_urlopen", fake_urlopen)
    koina._describe_koina_model_cached.cache_clear()
    predicted = koina.predict_fragments_koina("PEPTIDEK", 2, model="Prosit_2020_intensity_HCD", cache_dir=str(tmp_path))
    observed = ObservedSpectrum(mz=[200.0, 300.0, 400.0], intensity=[100.0, 40.0, 50.0])

    assert [fragment.intensity for fragment in predicted.fragments] == [1.0, 0.0, 0.5]
    assert _score(observed, predicted, "legacy_v1").total_predicted_ions == 3
    assert _score(observed, predicted, "v2").total_predicted_ions == 2
