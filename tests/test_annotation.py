from __future__ import annotations

import csv
from pathlib import Path

from proteomics_mcp.core.annotation import annotate_observed_ions, generate_terminal_fragments, generate_theoretical_ions
from proteomics_mcp.models.schemas import ObservedSpectrum


def test_internal_annotation_counts_terminal_ions():
    fragments = generate_terminal_fragments("PEPTIDE", ion_types="by", max_ion_charge=1)
    b1 = next(fragment for fragment in fragments if fragment["annotation"] == "b1+")
    y1 = next(fragment for fragment in fragments if fragment["annotation"] == "y1+")
    observed = ObservedSpectrum(
        mz=[b1["mz"] + 0.01, y1["mz"] - 0.01, 900.0],
        intensity=[10.0, 20.0, 5.0],
        precursor_charge=2,
    )

    result = annotate_observed_ions(observed, peptidoform="PEPTIDE", tolerance=0.05, tolerance_unit="Da", ion_types="by")

    assert result["engine"] == "proteomics_mcp_terminal_ion_annotator"
    assert result["annotated_peak_count"] == 2
    assert result["ion_type_counts"] == {"b": 1, "y": 1}
    assert result["annotations"][:2] == ["b1+", "y1+"]
    assert result["matches"][0]["mz_error_unit"] == "Da"


def test_terminal_and_exotic_ions_match_reference_table():
    table = Path(__file__).parent / "fixtures" / "residue_ion_reference.csv"
    rows = list(csv.DictReader(table.read_text(encoding="utf-8").splitlines()))

    for row in rows:
        residue = row["residue"]
        n_terminal = {fragment["annotation"]: fragment for fragment in generate_terminal_fragments(f"{residue}G", ion_types="all", max_ion_charge=1)}
        c_terminal = {fragment["annotation"]: fragment for fragment in generate_terminal_fragments(f"G{residue}", ion_types="all", max_ion_charge=1)}
        expected = {
            "a1+": row["a_1plus"],
            "a1•+": row["a+1_1plus"],
            "b1+": row["b_1plus"],
            "c1+": row["c_1plus"],
            "d1+": row["d_primary_mz_1plus"],
            "d-alt1+": row["d_alt_mz_1plus"],
        }
        for label, value in expected.items():
            if value:
                assert abs(n_terminal[label]["mz"] - float(value)) < 1e-5
        expected = {
            "x1+": row["x_1plus"],
            "y1+": row["y_1plus"],
            "z1+": row["z_1plus"],
            "z1•+": row["z-dot_1plus"],
            "w1+": row["w_primary_mz_1plus"],
            "w-alt1+": row["w_alt_mz_1plus"],
        }
        for label, value in expected.items():
            if value:
                assert abs(c_terminal[label]["mz"] - float(value)) < 1e-5


def test_side_chain_ions_use_the_cleavage_site_residue_in_longer_peptides():
    # With two residues, the first and last residue of a C-terminal fragment coincide; use longer fragments (#79).
    table = Path(__file__).parent / "fixtures" / "residue_ion_reference.csv"
    rows = {row["residue"]: row for row in csv.DictReader(table.read_text(encoding="utf-8").splitlines())}
    glycine = float(rows["G"]["residue_mass"])

    for residue, row in rows.items():
        # N-terminal fragment G-G-X of GGXG: d3 loses part of X's side chain.
        n_terminal = {f["annotation"]: f for f in generate_terminal_fragments(f"GG{residue}G", ion_types="all", max_ion_charge=1)}
        # C-terminal fragment X-G-G of GXGG: w3 loses part of X's side chain.
        c_terminal = {f["annotation"]: f for f in generate_terminal_fragments(f"G{residue}GG", ion_types="all", max_ion_charge=1)}
        for label, column, fragments in (
            ("d3+", "d_primary_mz_1plus", n_terminal),
            ("d-alt3+", "d_alt_mz_1plus", n_terminal),
            ("w3+", "w_primary_mz_1plus", c_terminal),
            ("w-alt3+", "w_alt_mz_1plus", c_terminal),
        ):
            if row[column]:
                assert abs(fragments[label]["mz"] - (float(row[column]) + 2 * glycine)) < 1e-5, (residue, label)


def test_c_terminal_fragments_report_their_first_residue():
    fragments = generate_terminal_fragments("GPLAK", ion_types="y", max_ion_charge=1)

    assert {f["annotation"]: f["residue"] for f in fragments} == {"y4+": "P", "y3+": "L", "y2+": "A", "y1+": "K"}


def test_exotic_annotations_contribute_to_observed_signal():
    d_fragment = next(fragment for fragment in generate_terminal_fragments("IG", ion_types="exotic", max_ion_charge=1) if fragment["annotation"] == "d1+")
    observed = ObservedSpectrum(mz=[d_fragment["mz"], 900.0], intensity=[25.0, 75.0], precursor_charge=2)

    result = annotate_observed_ions(observed, peptidoform="IG", tolerance=0.05, ion_types="exotic")

    assert result["ion_type_counts"] == {"d": 1}
    assert result["annotated_intensity"] == 25.0
    assert result["annotated_intensity_fraction"] == 0.25


def test_modified_terminal_fragments_include_mass_shift():
    unmodified = next(fragment for fragment in generate_terminal_fragments("MPEPTIDE", ion_types="b", max_ion_charge=1) if fragment["annotation"] == "b1+")
    oxidized = next(
        fragment
        for fragment in generate_terminal_fragments("M[UNIMOD:35]PEPTIDE", ion_types="b", max_ion_charge=1)
        if fragment["annotation"] == "b1+"
    )

    assert abs((oxidized["mz"] - unmodified["mz"]) - 15.99491461957) < 1e-6


def test_numeric_bracket_mass_shift_is_supported():
    unmodified = next(fragment for fragment in generate_terminal_fragments("MPEPTIDE", ion_types="b", max_ion_charge=1) if fragment["annotation"] == "b1+")
    shifted = next(fragment for fragment in generate_terminal_fragments("M[15.994915]PEPTIDE", ion_types="b", max_ion_charge=1) if fragment["annotation"] == "b1+")

    assert abs((shifted["mz"] - unmodified["mz"]) - 15.994915) < 1e-6


def test_unimod_catalog_mass_shift_is_supported():
    unmodified = next(fragment for fragment in generate_terminal_fragments("KPEPTIDE", ion_types="b", max_ion_charge=1) if fragment["annotation"] == "b1+")
    shifted = next(fragment for fragment in generate_terminal_fragments("K[UNIMOD:34]PEPTIDE", ion_types="b", max_ion_charge=1) if fragment["annotation"] == "b1+")

    assert abs((shifted["mz"] - unmodified["mz"]) - 14.01565) < 1e-5


def test_c_terminal_ordinals_increase_with_mass():
    fragments = {fragment["annotation"]: fragment for fragment in generate_terminal_fragments("PEPTIDE", ion_types="y", max_ion_charge=1, max_isotope=0)}

    assert fragments["y1+"]["mz"] < fragments["y2+"]["mz"] < fragments["y3+"]["mz"]
    assert fragments["y6+"]["mz"] > fragments["y1+"]["mz"]


def test_auxiliary_ion_types_are_generated_and_matched():
    theoretical = {fragment["annotation"]: fragment for fragment in generate_theoretical_ions("PEPTIDE", ion_types="immonium,reporter,precursor", precursor_charge=2, max_isotope=0)}
    observed = ObservedSpectrum(
        mz=[theoretical["Immonium(P)"]["mz"], theoretical["TMT126"]["mz"], theoretical["p+"]["mz"]],
        intensity=[20.0, 30.0, 50.0],
        precursor_charge=2,
    )

    result = annotate_observed_ions(observed, peptidoform="PEPTIDE", tolerance=0.05, ion_types="immonium,reporter,precursor")

    assert result["annotated_peak_count"] == 3
    assert result["ion_type_counts"] == {"immonium": 1, "reporter": 1, "precursor": 1}
    assert result["annotations"] == ["Immonium(P)", "TMT126", "p+"]


# Precursor-related ions come from the peptidoform's own mass, with every modification it carries (#174)


def test_precursor_ions_carry_every_modification():
    import pytest

    from proteomics_mcp.core.annotation import PROTON_MASS, generate_precursor_related_ions, peptidoform_neutral_mass

    expected = {
        "PEPK[UNIMOD:737]": 699.4238,  # TMT6plex: was 470.26, without the label
        "PEPC[UNIMOD:5]K": 616.2759,  # carbamyl: was 573.27
        "PEPS[+79.966331]K": 637.2593,  # a mass shift: was 557.29
        "PEPTIDEK-[UNIMOD:2]": 927.4782,  # C-terminal amidation: was 928.46
        "[UNIMOD:1]-PEPM[UNIMOD:35]S[UNIMOD:21]C[UNIMOD:4]N[UNIMOD:7]K": 1101.3628,
    }
    for peptidoform, mz in expected.items():
        [ion] = generate_precursor_related_ions(peptidoform, precursor_charge=1)
        assert ion["mz"] == pytest.approx(mz, abs=1e-4), peptidoform
        assert ion["mz"] == peptidoform_neutral_mass(peptidoform) + PROTON_MASS


def test_no_precursor_ions_when_a_modification_is_not_understood(monkeypatch):
    from proteomics_mcp.core import annotation

    monkeypatch.setattr(annotation, "unimod_mass", lambda token: None)

    # before, an unreadable modification was left out of the mass, and the ions were placed at the unmodified mass
    assert annotation.generate_precursor_related_ions("PEPK[NotAModification]", precursor_charge=2) == []
    assert annotation.generate_precursor_related_ions("PEPTIDEK", precursor_charge=2) != []
