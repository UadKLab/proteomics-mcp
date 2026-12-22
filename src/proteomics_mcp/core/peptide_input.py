"""Checks on a peptidoform and charge given to a tool, before anything is predicted or scored (#196).

A ProForma peptidoform may carry its precursor charge as a trailing "/z" ("PEPTIDE/2"). The package keeps the charge
in its own field, so the suffix is read once, where a candidate enters, and every backend, the annotator and the
scores see the same peptidoform without it.
"""

from __future__ import annotations

import re
from typing import Any

_CHARGE_SUFFIX = re.compile(r"^(?P<peptidoform>.*?)/(?P<charge>[+-]?\d+)$", re.DOTALL)
_BRACKETS = re.compile(r"\[[^\]]*\]|\{[^}]*\}")


def split_charge(peptidoform: Any, charge: Any, *, field: str = "peptidoform", charge_field: str = "charge") -> tuple[Any, Any]:
    """Remove a trailing "/z" from the peptidoform and return (peptidoform, charge).

    The suffix fills in a missing charge. When both are given and differ, the input is contradictory and a
    ValueError names both fields.
    """
    if not isinstance(peptidoform, str):
        return peptidoform, charge
    found = _CHARGE_SUFFIX.match(peptidoform.strip())
    if found is None:
        return peptidoform, charge
    suffix = int(found.group("charge"))
    if charge not in (None, "") and check_charge(charge, field=charge_field) != suffix:
        raise ValueError(
            f"'{field}' {peptidoform!r} carries charge {suffix} (the '/{suffix}' suffix), but '{charge_field}' is {int(charge)}. "
            f"Give the charge once, or make them agree."
        )
    return found.group("peptidoform"), suffix


def check_charge(charge: Any, *, field: str = "charge") -> int:
    """The charge as a positive integer, or a ValueError naming the field."""
    value: int | None = None
    if isinstance(charge, bool):
        value = None
    elif isinstance(charge, int):
        value = charge
    elif isinstance(charge, float) and charge.is_integer():
        value = int(charge)
    elif isinstance(charge, str) and charge.strip().lstrip("+").isdigit():
        value = int(charge.strip().lstrip("+"))
    if value is None or value < 1:
        raise ValueError(f"'{field}' must be a positive integer, got {charge!r}.")
    return value


def check_peptidoform(peptidoform: Any, *, field: str = "peptidoform") -> str:
    """The peptidoform, or a ValueError naming the field when it is empty or has characters that are not residues.

    Modifications are not judged here (the predictors and the annotator report the ones they cannot use); only the
    residue letters outside brackets are, so that a typo such as "PEPT1DE" fails before any prediction.
    """
    from proteomics_mcp.adapters.modifications import normalize_peptidoform_to_unimod_style
    from proteomics_mcp.core.annotation import AA_RESIDUE_MASS

    if not isinstance(peptidoform, str) or not peptidoform.strip():
        raise ValueError(f"'{field}' must be a non-empty peptide sequence, got {peptidoform!r}.")
    text = normalize_peptidoform_to_unimod_style(peptidoform) or peptidoform
    bare = _BRACKETS.sub("", text.strip())
    bare = re.sub(r"^-|-$", "", bare)  # the hyphen of a terminal modification, "[UNIMOD:1]-PEPTIDE"
    bad = sorted({char for char in bare if char not in AA_RESIDUE_MASS})
    if bad:
        shown = ", ".join(repr(char) for char in bad)
        raise ValueError(
            f"'{field}' {peptidoform!r} has characters that are not amino-acid residues: {shown}. "
            "Use one-letter residue codes, with modifications in square brackets (e.g. M[UNIMOD:35])."
        )
    if not bare:
        raise ValueError(f"'{field}' {peptidoform!r} has no residues.")
    return peptidoform
