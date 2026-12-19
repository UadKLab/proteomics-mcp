"""The same spectra identified by two engines: where do they agree, and which candidate does the spectrum support when
they do not? (#206)

The Candidatus Scalindua brodae run of PXD044934 was identified by Proteome Discoverer (Sequest HT, Percolator) and by
Casanovo (de novo). The two deposited tables are joined on the run's scans, the peptides are compared (I and L equal,
modifications in UNIMOD form), and on every scan both engines identified, both candidates are scored against the
spectrum with MS2PIP (HCD) and Koina Prosit 2020 HCD.

    uv run python analyses/206_cross_engine/cross_engine.py --out DIR --thermo-raw-parser PATH

See README.md in this folder. Everything is written to --out (downloads to --cache-dir, by default DIR/cache).
"""

from __future__ import annotations

import argparse
import csv
import gzip
import importlib.util
import json
import re
import statistics
import sys
import threading
import time
import warnings
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

REPO_ROOT = Path(__file__).resolve().parents[2]


def _module(name: str, relative: str):
    spec = importlib.util.spec_from_file_location(name, REPO_ROOT / relative)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


td = _module("target_decoy_204", "analyses/204_target_decoy/target_decoy.py")  # the models, and through it #207's helpers
rm = td.rm

# --- settings ---------------------------------------------------------------------------------------------------------

PD = rm.DATASETS["sbrodae_pd"]
CASANOVO = rm.DATASETS["sbrodae_casanovo"]
RUN, PRIDE = PD["run"], PD["pride"]
MODELS = td.MODELS
DEFAULT_MODELS = ["ms2pip", "prosit"]
METRICS = {
    "spectral_angle": "Spectral angle",
    "matched_ion_fraction": "Matched-ion fraction",
    "explained_intensity_fraction": "Explained intensity",
    "xcorr": "XCorr",
    "hyperscore": "Hyperscore",
}
PREDICTOR_FREE = {"xcorr", "hyperscore"}  # computed on the theoretical b/y ions: the same under every model
EXTRA = ["cosine_similarity", "matched_ion_count", "precursor_mass_error_corrected_ppm", "precursor_isotope_error"]
PROSIT_MODIFICATIONS = {"UNIMOD:35", "UNIMOD:4"}  # what Prosit 2020 HCD takes on Koina; anything else is refused (HTTP 400)
PROSIT_MAX_LENGTH, PROSIT_MAX_CHARGE = 30, 6
KOINA_TRIES = 6  # Koina (or DNS) fails now and then; the waits between tries are 5, 10, 20, 40 and 60 s
PRECURSOR_PPM = 20.0  # a candidate "fits the precursor" within this, after the isotope correction the package applies
CATEGORIES = {
    "agree": "Same peptide",
    "modifications": "Same residues, other modifications",
    "sequence": "Different sequence",
}
CASANOVO_BINS = [0.0, 0.1, 0.3, 0.5, 0.7, 0.9, 1.0]
CANDIDATE_PROBABILITY = 0.9  # disagreements at or above this Casanovo probability are listed one by one (candidates.csv)
FIT_GROUPS = ("any", "fits", "does not fit")  # Casanovo's peptide and the precursor mass
PEP_BINS = [0.0, 1e-4, 1e-3, 1e-2, 1.0]
SEED = 206

STYLE = rm.STYLE
CATEGORY_COLORS = {"agree": "#068D9D", "modifications": "#9792E3", "sequence": "#5F9631"}
ROLE_COLORS = {"agree": "#068D9D", "pd": "#B8336A", "casanovo": "#FA824C"}
ROLE_NAMES = {"agree": "same peptide (both engines)", "pd": "PD's peptide, where they differ", "casanovo": "Casanovo's peptide, where they differ"}
ROLE_STYLES = {"agree": "-", "pd": "-", "casanovo": (0, (3, 1.5))}
GREY = {"pd_only": "#64748B", "casanovo_only": "#64748B", "neither": "#A6B3C2"}
FIGURE = "figure_206_cross_engine"
SHORT_LABELS = {"agree": "Both: same peptide", "modifications": "Both: other modifications", "sequence": "Both: different sequence",
                "empty Casanovo prediction": "PD only: empty prediction", "no Casanovo prediction": "PD only: no prediction",
                "prediction not resolved to one scan": "PD only: scan unresolved", "Casanovo only": "Casanovo only",
                "neither": "Neither (MS2 scans)"}


def log(message: str) -> None:
    print(f"[206] {message}", file=sys.stderr, flush=True)


# --- peptides ---------------------------------------------------------------------------------------------------------

_MODIFICATION = re.compile(r"\[[^\]]*\]-?")


def residues_only(peptidoform: str) -> str:
    return _MODIFICATION.sub("", peptidoform)


def il_equal(peptidoform: str) -> str:
    """The peptidoform with every I residue written as L (modification names untouched)."""
    return re.sub(r"(\[[^\]]*\])|I", lambda m: m.group(1) or "L", peptidoform)


def compare(pd_peptide: str, casanovo_peptide: str) -> str:
    """agree (same residues and modifications, I = L), modifications (same residues, other modifications) or sequence."""
    a, b = il_equal(pd_peptide), il_equal(casanovo_peptide)
    if a == b:
        return "agree"
    return "modifications" if residues_only(a) == residues_only(b) else "sequence"


def modifications(peptidoform: str) -> set[str]:
    return {m.strip("[]-") for m in _MODIFICATION.findall(peptidoform)}


def unsupported(model: str, peptidoform: str, charge: int) -> str | None:
    """Why a model cannot predict this peptide (checked before asking Koina), or None."""
    if MODELS[model]["predictor_backend"] != "koina":
        return None
    if len(residues_only(peptidoform)) > PROSIT_MAX_LENGTH:
        return f"longer than {PROSIT_MAX_LENGTH} residues (Prosit limit)"
    if charge > PROSIT_MAX_CHARGE:
        return f"charge above {PROSIT_MAX_CHARGE} (Prosit limit)"
    other = sorted(modifications(peptidoform) - PROSIT_MODIFICATIONS)
    if other:
        return f"modification Prosit 2020 does not take ({', '.join(other)})"
    return None


# --- the join ---------------------------------------------------------------------------------------------------------


def precursor_key(mz: Any, charge: Any) -> tuple[str, int]:
    return f"{float(mz):.5f}", int(charge)


def label_matches(pd_row: dict[str, Any], label: str) -> str | None:
    """How a Casanovo label (the identification it was evaluated against) matches a PD PSM: 'label', 'initiator Met'
    (PD reports the protein N-terminal Met as removed, the label keeps it) or None."""
    peptide = pd_row["peptidoform"]
    if label == peptide:
        return "label"
    if "Met-loss" in str((pd_row.get("source_columns") or {}).get("Modifications", "")):
        head = re.match(r"^(\[[^\]]*\]-)?", peptide).group(0)
        if label in (f"M{peptide}", f"{head}M{peptide[len(head):]}"):
            return "initiator Met"
    return None


def link(casanovo: list[dict[str, str]], pd_rows: list[dict[str, Any]]) -> dict[str, dict[str, Any]]:
    """Casanovo reports no scan. A prediction gets the scan of the PD PSM with the same precursor (m/z as written, to
    5 decimals, and charge) whose sequence is the prediction's label. The label is PD's identification, so the join
    never looks at what Casanovo predicted and cannot favour agreement."""
    by_key: dict[tuple[str, int], list[dict[str, Any]]] = defaultdict(list)
    for row in pd_rows:
        by_key[precursor_key(row["precursor_mz"], row["precursor_charge"])].append(row)
    links = {}
    for prediction in casanovo:
        candidates = by_key.get(precursor_key(prediction["precursor_mz"], prediction["precursor_charge"]), [])
        matching = [(row, how) for row in candidates if (how := label_matches(row, prediction.get("targets", "")))]
        if not candidates:
            links[prediction["prediction_id"]] = {"pd": None, "status": "no PD PSM with this precursor"}
        elif len(matching) == 1:
            row, how = matching[0]
            links[prediction["prediction_id"]] = {"pd": row, "status": "linked" if how == "label" else "linked (initiator Met)"}
        elif matching:
            links[prediction["prediction_id"]] = {"pd": None, "status": "ambiguous: several PD PSMs with this precursor and label",
                                                 "scans": sorted(int(r["scan_number"]) for r, _ in matching)}
        else:
            links[prediction["prediction_id"]] = {"pd": None, "status": "label differs from the PD PSM(s) of this precursor"}
    return links


def _float(value: Any) -> float | None:
    try:
        return None if value in (None, "") else float(value)
    except (TypeError, ValueError):
        return None


def join(pd_rows: list[dict[str, Any]], casanovo_raw: list[dict[str, str]], casanovo_rows: list[dict[str, Any]],
         links: dict[str, dict[str, Any]]) -> tuple[list[dict[str, Any]], list[dict[str, Any]]]:
    """One row per PD PSM (scan) with the Casanovo prediction linked to it, and the predictions without a scan."""
    predicted = {str(r["candidate_id"]): r for r in casanovo_rows}  # non-empty predictions, UNIMOD peptidoforms
    by_scan: dict[int, dict[str, str]] = {}
    unresolved_scans: set[int] = set()
    unplaced = []
    for prediction in casanovo_raw:
        info = links[prediction["prediction_id"]]
        if info["pd"] is not None:
            by_scan[int(info["pd"]["scan_number"])] = prediction | {"link": info["status"]}
        else:
            unresolved_scans.update(info.get("scans", []))
            unplaced.append({"prediction_id": prediction["prediction_id"], "status": info["status"],
                             "predictions": prediction.get("predictions"), "targets": prediction.get("targets"),
                             "precursor_mz": prediction.get("precursor_mz"), "precursor_charge": prediction.get("precursor_charge")})
    rows = []
    for psm in sorted(pd_rows, key=lambda r: int(r["scan_number"])):
        scan = int(psm["scan_number"])
        src = psm.get("source_columns") or {}
        row = {"scan_number": scan, "precursor_mz": psm["precursor_mz"], "precursor_charge": psm["precursor_charge"],
               "pd_peptidoform": psm["peptidoform"], "pd_xcorr": psm.get("raw_score"), "pd_q_value": _float(src.get("Percolator q-Value")),
               "pd_pep": _float(src.get("Percolator PEP")), "pd_confidence": src.get("Confidence"),
               "prediction_id": None, "casanovo_peptidoform": None, "casanovo_probability": None, "casanovo_log_prob": None,
               "link": None, "category": None, "il_only": None}
        prediction = by_scan.get(scan)
        if prediction is None:
            row["category"] = "pd_only: prediction not resolved to one scan" if scan in unresolved_scans else "pd_only: no Casanovo prediction"
        else:
            row |= {"prediction_id": prediction["prediction_id"], "link": prediction["link"], "casanovo_log_prob": _float(prediction.get("log_probs"))}
            candidate = predicted.get(str(prediction["prediction_id"]))
            if candidate is None or not candidate.get("peptidoform"):
                row["category"] = "pd_only: empty Casanovo prediction"
            else:
                row["casanovo_peptidoform"] = candidate["peptidoform"]
                row["casanovo_probability"] = candidate.get("confidence")
                row["category"] = compare(psm["peptidoform"], candidate["peptidoform"])
                row["il_only"] = row["category"] == "agree" and psm["peptidoform"] != candidate["peptidoform"]
        rows.append(row)
    return rows, unplaced


def overlap(joined: list[dict[str, Any]], unplaced: list[dict[str, Any]], ms2_scans: int | None) -> list[dict[str, Any]]:
    counts = Counter(r["category"] for r in joined)
    shared = sum(counts[c] for c in CATEGORIES)
    pd_only = sum(v for k, v in counts.items() if k.startswith("pd_only"))
    casanovo_only = sum(1 for u in unplaced if u["status"] == "no PD PSM with this precursor")
    out = [{"group": "both", "category": c, "label": CATEGORIES[c], "scans": counts[c]} for c in CATEGORIES]
    out += [{"group": "pd_only", "category": k.split(": ", 1)[1], "label": "PD only: " + k.split(": ", 1)[1], "scans": v}
            for k, v in sorted(counts.items()) if k.startswith("pd_only")]
    out.append({"group": "casanovo_only", "category": "Casanovo only", "label": "Casanovo only", "scans": casanovo_only})
    if ms2_scans is not None:
        out.append({"group": "neither", "category": "neither", "label": "MS2 scans identified by neither", "scans": ms2_scans - len(joined) - casanovo_only})
    out.append({"group": "total", "category": "shared", "label": "Scans identified by both", "scans": shared})
    out.append({"group": "total", "category": "pd_only", "label": "Scans identified by PD only", "scans": pd_only})
    return out


# --- spectra ----------------------------------------------------------------------------------------------------------


def run_spectra(feather: Path, scans: list[int]) -> tuple[dict[int, dict[str, Any]], int]:
    """The run's spectra of these scans (the Feather table read once), and the run's number of MS2 spectra."""
    from proteomics_mcp.core import spectrum_loader

    frame = spectrum_loader.load_spectrum_table(feather)
    original = spectrum_loader.load_spectrum_table
    spectrum_loader.load_spectrum_table = lambda _path: frame  # load_spectrum_from_table reads the table on every call
    try:
        spectra = {}
        for scan in scans:
            try:
                spectra[scan] = spectrum_loader.load_spectrum_from_table(feather, scan_number=scan).model_dump()
            except LookupError as exc:  # recorded as missing below
                log(f"scan {scan}: {str(exc)[:120]}")
    finally:
        spectrum_loader.load_spectrum_table = original
    ms2 = int((frame["ms_level"] == 2).sum()) if "ms_level" in frame else len(frame)
    return spectra, ms2


def write_spectra(path: Path, spectra: dict[int, dict[str, Any]], ms2_scans: int | None) -> None:
    with gzip.open(path, "wt", encoding="utf-8") as handle:
        handle.write(json.dumps({"header": True, "run": RUN, "pride": PRIDE, "ms2_scans": ms2_scans}) + "\n")
        for scan in sorted(spectra):
            handle.write(json.dumps({"scan_number": scan, "observed": spectra[scan]}) + "\n")


def read_spectra(path: Path) -> tuple[dict[int, dict[str, Any]], int | None]:
    opener = gzip.open if path.suffix == ".gz" else open
    spectra, ms2 = {}, None
    with opener(path, "rt", encoding="utf-8") as handle:
        for line in handle:
            if not line.strip():
                continue
            record = json.loads(line)
            if record.get("header"):
                ms2 = record.get("ms2_scans")
            else:
                spectra[int(record["scan_number"])] = record["observed"]
    return spectra, ms2


# --- scoring ----------------------------------------------------------------------------------------------------------


def candidates(row: dict[str, Any]) -> dict[str, str]:
    if row["category"] == "agree":
        return {"agree": row["pd_peptidoform"]}
    return {"pd": row["pd_peptidoform"], "casanovo": row["casanovo_peptidoform"]}


def retry_wait(attempt: int) -> float:
    return min(60.0, 5.0 * 2 ** (attempt - 1))


def score_one(observed: dict[str, Any], peptidoform: str, charge: int, model: str, config_path: str | None,
              full: bool = False) -> dict[str, Any]:
    from proteomics_mcp.tools.workflows import score_spectrum_tool

    reason = unsupported(model, peptidoform, charge)
    if reason:
        return {"error": reason}
    candidate = {"candidate_id": peptidoform, "source_engine": "analysis_206", "peptidoform": peptidoform, "precursor_charge": charge}
    out: dict[str, Any] = {}
    for attempt in range(1, KOINA_TRIES + 1):
        try:
            result = score_spectrum_tool(candidate, observed, predictor_backend=MODELS[model]["predictor_backend"],
                                         predictor_model=MODELS[model]["predictor_model"], config_path=config_path)
        except ValueError as exc:  # the model cannot predict this peptide
            return {"error": f"{type(exc).__name__}: {str(exc)[:160]}"}
        except Exception as exc:  # noqa: BLE001 - Koina times out or answers 5xx now and then; retried
            out = {"error": f"{type(exc).__name__}: {str(exc)[:160]}"}
            if 400 <= getattr(exc, "code", 0) < 500:  # an HTTP 4xx refusal does not change on a second try
                return out
            if attempt < KOINA_TRIES:
                time.sleep(retry_wait(attempt))
            continue
        if full:
            return result
        settings = result.get("scoring_settings") or {}
        return {**{m: result.get(m) for m in [*METRICS, *EXTRA]}, "collision_energy": settings.get("collision_energy"),
                "collision_energy_source": settings.get("collision_energy_source")}
    return out


def score_all(joined: list[dict[str, Any]], spectra: dict[int, dict[str, Any]], models: list[str], config_path: str | None,
              workers: int) -> list[dict[str, Any]]:
    shared = [r for r in joined if r["category"] in CATEGORIES and r["scan_number"] in spectra]
    tasks = [(row, role, peptide) for row in shared for role, peptide in candidates(row).items()]
    rows: list[dict[str, Any]] = []
    lock = threading.Lock()
    done = [0]

    def run(task: tuple[dict[str, Any], str, str], model: str) -> dict[str, Any]:
        row, role, peptide = task
        charge = int(spectra[row["scan_number"]].get("precursor_charge") or row["precursor_charge"])
        scored = score_one(spectra[row["scan_number"]], peptide, charge, model, config_path)
        with lock:
            done[0] += 1
            if done[0] % 1000 == 0:
                log(f"  scored {done[0]}/{len(tasks) * len(models)} candidate-model pairs")
        return {"scan_number": row["scan_number"], "category": row["category"], "model": model, "role": role,
                "peptidoform": peptide, "precursor_charge": charge, **scored}

    for model in models:
        # MS2PIP runs in-process (one at a time); Koina is a web service, asked in parallel
        pool_size = workers if MODELS[model]["predictor_backend"] == "koina" else 1
        with ThreadPoolExecutor(max_workers=pool_size) as pool:
            rows += list(pool.map(lambda t, m=model: run(t, m), tasks))
    return rows


# --- summaries --------------------------------------------------------------------------------------------------------


def _quartiles(values: list[float]) -> tuple[float | None, float | None, float | None]:
    if not values:
        return None, None, None
    if len(values) == 1:
        return values[0], values[0], values[0]
    q1, median, q3 = statistics.quantiles(values, n=4, method="inclusive")
    return median, q1, q3


def _value(row: dict[str, Any] | None, metric: str) -> float | None:
    if row is None or row.get("error"):
        return None
    return _float(row.get(metric))


def by_scan(scores: list[dict[str, Any]]) -> dict[tuple[int, str], dict[str, dict[str, Any]]]:
    out: dict[tuple[int, str], dict[str, dict[str, Any]]] = defaultdict(dict)
    for row in scores:
        out[(row["scan_number"], row["model"])][row["role"]] = row
    return out


def metric_summary(scores: list[dict[str, Any]], models: list[str]) -> list[dict[str, Any]]:
    """Median and quartiles of each metric: the agreed peptide, and PD's and Casanovo's peptides where they differ (the
    scans where the model scored both)."""
    paired = by_scan(scores)
    out = []
    for model in models:
        for metric in METRICS:
            groups: dict[str, list[float]] = {"agree": [], "pd": [], "casanovo": []}
            for (scan, m), roles in paired.items():
                if m != model:
                    continue
                if "agree" in roles:
                    if (v := _value(roles["agree"], metric)) is not None:
                        groups["agree"].append(v)
                elif (a := _value(roles.get("pd"), metric)) is not None and (b := _value(roles.get("casanovo"), metric)) is not None:
                    groups["pd"].append(a)
                    groups["casanovo"].append(b)
            for role, values in groups.items():
                median, q1, q3 = _quartiles(values)
                out.append({"model": model, "metric": metric, "group": role, "n": len(values), "median": median, "q1": q1, "q3": q3})
    return out


def casanovo_fits(scores: list[dict[str, Any]]) -> dict[int, bool]:
    """Per disagreement scan, whether Casanovo's peptide fits the precursor mass (model-independent: any model's row)."""
    out: dict[int, bool] = {}
    for row in scores:
        if row["role"] == "casanovo" and row.get("precursor_mass_error_corrected_ppm") not in (None, ""):
            out.setdefault(row["scan_number"], abs(float(row["precursor_mass_error_corrected_ppm"])) <= PRECURSOR_PPM)
    return out


def winners(scores: list[dict[str, Any]], joined: list[dict[str, Any]], models: list[str]) -> list[dict[str, Any]]:
    """Where the engines disagree: which candidate the spectrum supports better, per model, metric, kind of
    disagreement and whether Casanovo's peptide fits the precursor mass (both candidates scored by that model)."""
    paired = by_scan(scores)
    kind = {r["scan_number"]: r["category"] for r in joined}
    fits = casanovo_fits(scores)
    out = []
    for model, metric, group, fit in ((m, x, g, f) for m in models for x in METRICS for g in ("sequence", "modifications", "all")
                                      for f in FIT_GROUPS):
        diffs = []
        for (scan, m), roles in paired.items():
            if m != model or "agree" in roles or (group != "all" and kind[scan] != group):
                continue
            if fit != "any" and fits.get(scan) != (fit == "fits"):
                continue
            a, b = _value(roles.get("pd"), metric), _value(roles.get("casanovo"), metric)
            if a is not None and b is not None:
                diffs.append(b - a)
        n = len(diffs)
        out.append({"model": model, "metric": metric, "disagreement": group, "casanovo_precursor": fit, "pairs": n,
                    "pd_better": sum(d < -1e-9 for d in diffs), "casanovo_better": sum(d > 1e-9 for d in diffs),
                    "tie": sum(abs(d) <= 1e-9 for d in diffs),
                    "pd_better_fraction": sum(d < -1e-9 for d in diffs) / n if n else None,
                    "casanovo_better_fraction": sum(d > 1e-9 for d in diffs) / n if n else None,
                    "median_difference_casanovo_minus_pd": statistics.median(diffs) if diffs else None})
    return out


def precursor_fit(scores: list[dict[str, Any]], joined: list[dict[str, Any]]) -> dict[str, Any]:
    """Of the disagreements, how often each candidate's mass fits the precursor (model-independent: any model's row)."""
    fits: dict[str, Counter] = {"pd": Counter(), "casanovo": Counter()}
    seen: set[tuple[int, str]] = set()
    for row in scores:
        if row["role"] not in fits or (row["scan_number"], row["role"]) in seen or row.get("precursor_mass_error_corrected_ppm") in (None, ""):
            continue
        seen.add((row["scan_number"], row["role"]))
        fits[row["role"]]["fits" if abs(float(row["precursor_mass_error_corrected_ppm"])) <= PRECURSOR_PPM else "does not fit"] += 1
    return {role: dict(counter) for role, counter in fits.items()}


def candidates_table(joined: list[dict[str, Any]], scores: list[dict[str, Any]], models: list[str]) -> list[dict[str, Any]]:
    """The disagreements where Casanovo is most sure of its peptide, one row each: candidates for a closer look."""
    paired = by_scan(scores)
    fits = casanovo_fits(scores)
    out = []
    for r in joined:
        if r["category"] not in CATEGORIES or r["category"] == "agree" or r["casanovo_probability"] is None:
            continue
        if float(r["casanovo_probability"]) < CANDIDATE_PROBABILITY:
            continue
        entry = {"scan_number": r["scan_number"], "precursor_charge": r["precursor_charge"], "category": r["category"],
                 "pd_peptidoform": r["pd_peptidoform"], "casanovo_peptidoform": r["casanovo_peptidoform"],
                 "casanovo_probability": r["casanovo_probability"], "pd_pep": r["pd_pep"], "casanovo_fits_precursor": fits.get(r["scan_number"])}
        for role in ("pd", "casanovo"):
            any_row = next((paired[(r["scan_number"], m)].get(role) for m in models if paired.get((r["scan_number"], m), {}).get(role)), None)
            entry[f"{role}_precursor_ppm"] = None if any_row is None else _float(any_row.get("precursor_mass_error_corrected_ppm"))
        for metric, model_list in (("spectral_angle", models), ("xcorr", models[:1]), ("hyperscore", models[:1])):
            for model in model_list:
                roles = paired.get((r["scan_number"], model), {})
                suffix = "" if metric in PREDICTOR_FREE else f"_{model}"
                for role in ("pd", "casanovo"):
                    entry[f"{role}_{metric}{suffix}"] = _value(roles.get(role), metric)
        out.append(entry)
    return sorted(out, key=lambda e: (-float(e["casanovo_probability"]), e["scan_number"]))


def _bin_label(low: float, high: float, scientific: bool) -> str:
    fmt = (lambda v: f"{v:g}") if scientific else (lambda v: f"{v:.1f}")
    return f"{fmt(low)}–{fmt(high)}"


def by_confidence(joined: list[dict[str, Any]], scores: list[dict[str, Any]], models: list[str]) -> list[dict[str, Any]]:
    """Agreement and, among the disagreements, how often the spectrum supports Casanovo's peptide better (spectral angle
    per model; hyperscore, which needs no model), by Casanovo's sequence probability and by PD's Percolator PEP."""
    paired = by_scan(scores)
    out = []
    for engine, field, bins, scientific in (("Casanovo", "casanovo_probability", CASANOVO_BINS, False), ("PD", "pd_pep", PEP_BINS, True)):
        for low, high in zip(bins, bins[1:]):
            last = high == bins[-1]
            rows = [r for r in joined if r["category"] in CATEGORIES and r[field] is not None
                    and low <= float(r[field]) and (float(r[field]) <= high if last else float(r[field]) < high)]
            differ = [r for r in rows if r["category"] != "agree"]
            entry = {"engine": engine, "score": "sequence probability" if engine == "Casanovo" else "Percolator PEP",
                     "bin": _bin_label(low, high, scientific), "scans": len(rows), "agree": len(rows) - len(differ),
                     "agreement": (len(rows) - len(differ)) / len(rows) if rows else None, "disagree": len(differ)}
            for metric, model_list in (("spectral_angle", models), ("hyperscore", models[:1])):
                for model in model_list:
                    diffs = []
                    for r in differ:
                        roles = paired.get((r["scan_number"], model), {})
                        a, b = _value(roles.get("pd"), metric), _value(roles.get("casanovo"), metric)
                        if a is not None and b is not None:
                            diffs.append(b - a)
                    key = f"casanovo_better_{metric}" + ("" if metric in PREDICTOR_FREE else f"_{model}")
                    entry[key] = sum(d > 1e-9 for d in diffs) / len(diffs) if diffs else None
                    entry[key + "_pairs"] = len(diffs)
            out.append(entry)
    return out


# --- figure -----------------------------------------------------------------------------------------------------------


def pick_examples(joined: list[dict[str, Any]], scores: list[dict[str, Any]], model: str) -> tuple[int | None, int | None]:
    """A typical agreement (spectral angle nearest the agreements' median, 8-16 residues) and a typical sequence
    disagreement (both candidates fit the precursor, 8-16 residues, spectral-angle difference nearest the median)."""
    paired = by_scan(scores)
    category = {r["scan_number"]: r for r in joined}
    agree, differ = [], []
    for (scan, m), roles in paired.items():
        if m != model:
            continue
        if "agree" in roles:
            value = _value(roles["agree"], "spectral_angle")
            if value is not None and 8 <= len(residues_only(roles["agree"]["peptidoform"])) <= 16:
                agree.append((value, scan))
        elif category[scan]["category"] == "sequence":
            a, b = roles.get("pd"), roles.get("casanovo")
            va, vb = _value(a, "spectral_angle"), _value(b, "spectral_angle")
            if va is None or vb is None or not all(8 <= len(residues_only(r["peptidoform"])) <= 16 for r in (a, b)):
                continue
            if all(abs(_float(r.get("precursor_mass_error_corrected_ppm")) or 1e9) <= PRECURSOR_PPM for r in (a, b)):
                differ.append((vb - va, scan))

    def nearest_median(pairs: list[tuple[float, int]]) -> int | None:
        if not pairs:
            return None
        median = statistics.median(v for v, _ in pairs)
        return min(pairs, key=lambda p: (abs(p[0] - median), p[1]))[1]

    return nearest_median(agree), nearest_median(differ)


def _mirror(ax, result: dict[str, Any], observed: dict[str, Any], color: str, title: str, label_top: int = 5) -> None:
    mz, intensity = observed["mz"], observed["intensity"]
    top = max(intensity) if intensity else 1.0
    ions = [i for i in result.get("scored_ions") or [] if i.get("predicted_intensity") is not None]
    matched_mz = {round(float(i["observed_mz"]), 4) for i in ions if i.get("observed_mz") is not None}
    for x, y in zip(mz, intensity):
        matched = round(float(x), 4) in matched_mz
        ax.vlines(x, 0, y / top, color=STYLE["text"] if matched else "#C5CED9", lw=0.6 if matched else 0.45, zorder=3 if matched else 2)
    peak = max((float(i["predicted_intensity"]) for i in ions), default=1.0) or 1.0
    for ion in ions:
        ax.vlines(float(ion["mz"]), 0, -float(ion["predicted_intensity"]) / peak, color=color, lw=0.7, zorder=3)
    labelled = sorted((i for i in ions if i.get("observed_mz") is not None and i.get("observed_intensity")),
                      key=lambda i: -float(i["observed_intensity"]))[:label_top]
    for ion in labelled:
        ax.text(float(ion["observed_mz"]), float(ion["observed_intensity"]) / top + 0.03, str(ion["annotation"]).rstrip("+"),
                fontsize=5.5, ha="center", va="bottom", color=STYLE["text"])
    ax.axhline(0, color=STYLE["axis"], lw=0.6)
    ax.set_ylim(-1.12, 1.25)
    ax.set_yticks([-1, 0, 1], ["1", "0", "1"])
    ax.set_title(title, fontsize=6.8, loc="left", pad=3)
    rm._style_axes(ax)
    ax.grid(False)
    angle = result.get("spectral_angle")
    ax.text(0.99, 0.04, f"SA {angle:.2f}" if angle is not None else "", transform=ax.transAxes, ha="right", va="bottom",
            fontsize=6.5, color=color, fontweight="bold")


def plot(joined: list[dict[str, Any]], over: list[dict[str, Any]], scores: list[dict[str, Any]], spectra: dict[int, dict[str, Any]],
         models: list[str], examples: dict[str, Any], config_path: str | None, path: Path) -> dict[str, Any]:
    """(A) the identifications of the run's MS2 scans; (B) spectral angle of the agreed peptides and of both peptides where
    the engines differ, per model; (C) mirror plots of an agreement and of a disagreement (both candidates)."""
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import matplotlib.ticker
    from matplotlib.gridspec import GridSpec, GridSpecFromSubplotSpec
    from matplotlib.lines import Line2D

    shown: dict[str, Any] = {}
    with plt.rc_context({"font.family": "DejaVu Sans", "font.size": 7.5, "text.color": STYLE["text"], "axes.labelcolor": STYLE["text"],
                         "pdf.fonttype": 42}):
        fig = plt.figure(figsize=(7.3, 7.4))
        # the top row has its own margins: panel A needs room for its category names, panel C does not
        top = GridSpec(1, 2, figure=fig, width_ratios=[1, 1.05], wspace=0.32, left=0.215, right=0.985, top=0.875, bottom=0.585)
        grid = GridSpec(2, 1, figure=fig, height_ratios=[1, 1.25], hspace=0.42, left=0.075, right=0.985, top=0.93, bottom=0.07)
        b_grid = GridSpecFromSubplotSpec(1, len(models), subplot_spec=top[1], wspace=0.12)

        # (A) overlap
        ax = fig.add_subplot(top[0])
        bars = [r for r in over if r["group"] != "total"]
        bars = [r for r in bars if r["scans"] or r["group"] in ("casanovo_only",)]
        colors = [CATEGORY_COLORS.get(r["category"], GREY.get(r["group"], STYLE["muted"])) for r in bars]
        names = [SHORT_LABELS.get(r["category"], r["label"]) for r in bars]
        y = list(range(len(bars)))
        ax.barh(y, [r["scans"] for r in bars], color=colors, height=0.68, edgecolor="white", linewidth=1.0)
        widest = max(r["scans"] for r in bars) or 1
        for yi, r in zip(y, bars):
            ax.text(r["scans"] + widest * 0.015, yi, f"{r['scans']:,}", va="center", ha="left", fontsize=6.5, color=STYLE["text"])
        ax.set_yticks(y, names, fontsize=6.5)
        ax.invert_yaxis()
        ax.set_xlim(0, widest * 1.22)
        ax.xaxis.set_major_locator(matplotlib.ticker.MaxNLocator(4))
        ax.xaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, _pos: f"{v:,.0f}"))
        ax.set_xlabel("MS2 scans")
        rm._style_axes(ax)
        ax.grid(axis="y", visible=False)
        ax.text(-0.52, 1.08, "A", transform=ax.transAxes, fontsize=16, fontweight="bold", ha="right", va="bottom")

        # (B) spectral angle by group and model
        bins = [i / 40 for i in range(41)]
        paired = by_scan(scores)
        b_axes = []
        for col, model in enumerate(models):
            ax = fig.add_subplot(b_grid[col], sharey=b_axes[0] if b_axes else None)
            b_axes.append(ax)
            groups: dict[str, list[float]] = {"agree": [], "pd": [], "casanovo": []}
            for (scan, m), roles in paired.items():
                if m != model:
                    continue
                if "agree" in roles:
                    if (v := _value(roles["agree"], "spectral_angle")) is not None:
                        groups["agree"].append(v)
                elif (a := _value(roles.get("pd"), "spectral_angle")) is not None and (b := _value(roles.get("casanovo"), "spectral_angle")) is not None:
                    groups["pd"].append(a)
                    groups["casanovo"].append(b)
            for role, values in groups.items():
                if values:
                    ax.hist(values, bins=bins, density=True, histtype="step", color=ROLE_COLORS[role], lw=1.3 if role == "agree" else 1.1,
                            ls=ROLE_STYLES[role])
                    if role == "agree":
                        ax.hist(values, bins=bins, density=True, color=ROLE_COLORS[role], alpha=0.12, lw=0)
            ax.set_xlim(0, 1)
            ax.set_xticks([0, 0.5, 1], ["0", "0.5", "1"])
            ax.set_xlabel("Spectral angle")
            ax.set_title(MODELS[model]["title"], fontsize=7, pad=3)
            rm._style_axes(ax)
            ax.grid(axis="x", visible=False)
            if col:
                ax.tick_params(labelleft=False)
        b_axes[0].set_ylabel("Density")
        b_axes[0].text(-0.16, 1.08, "B", transform=b_axes[0].transAxes, fontsize=16, fontweight="bold", ha="right", va="bottom")
        handles = [Line2D([], [], color=ROLE_COLORS[r], ls=ROLE_STYLES[r], lw=1.3) for r in ROLE_COLORS]
        fig.legend(handles, list(ROLE_NAMES.values()), loc="upper center", bbox_to_anchor=(0.76, 0.995), ncol=1, fontsize=6.3, frameon=False,
                   handlelength=2.2)

        # (C) mirror plots
        c_grid = GridSpecFromSubplotSpec(2, 2, subplot_spec=grid[1], wspace=0.14, hspace=0.42)
        model = examples["model"]
        row_by_scan = {r["scan_number"]: r for r in joined}
        c_axes = []
        agree_scan, differ_scan = examples.get("agree"), examples.get("disagree")
        if agree_scan is not None:
            row = row_by_scan[agree_scan]
            observed = spectra[agree_scan]
            charge = int(observed.get("precursor_charge") or row["precursor_charge"])
            result = score_one(observed, row["pd_peptidoform"], charge, model, config_path, full=True)
            ax = fig.add_subplot(c_grid[:, 0])
            c_axes.append(ax)
            _mirror(ax, result, observed, ROLE_COLORS["agree"],
                    f"Agreement, scan {agree_scan}: {row['pd_peptidoform']}/{charge}+\n(PD and Casanovo; Casanovo p = {row['casanovo_probability']:.2f})")
            shown["agree"] = {"scan_number": agree_scan, "peptidoform": row["pd_peptidoform"], "charge": charge,
                              **{m: result.get(m) for m in METRICS}}
        if differ_scan is not None:
            row = row_by_scan[differ_scan]
            observed = spectra[differ_scan]
            charge = int(observed.get("precursor_charge") or row["precursor_charge"])
            shown["disagree"] = {"scan_number": differ_scan, "charge": charge}
            for r_index, (role, peptide, engine) in enumerate((("pd", row["pd_peptidoform"], "PD"), ("casanovo", row["casanovo_peptidoform"], "Casanovo"))):
                result = score_one(observed, peptide, charge, model, config_path, full=True)
                ax = fig.add_subplot(c_grid[r_index, 1], sharex=c_axes[-1] if len(c_axes) > 1 else None)
                c_axes.append(ax)
                extra = (f"PEP {row['pd_pep']:.1e}" if role == "pd" and row["pd_pep"] is not None
                         else f"p = {row['casanovo_probability']:.2f}" if role == "casanovo" and row["casanovo_probability"] is not None else "")
                _mirror(ax, result, observed, ROLE_COLORS[role],
                        (f"Disagreement, scan {differ_scan}\n" if r_index == 0 else "") + f"{engine}: {peptide}/{charge}+ ({extra})")
                shown["disagree"][role] = {"peptidoform": peptide, **{m: result.get(m) for m in METRICS}}
                if r_index == 0:
                    ax.tick_params(labelbottom=False)
        for ax in c_axes:
            ax.set_ylabel("Relative intensity", fontsize=6.5)
        if c_axes:
            c_axes[0].set_xlabel("m/z")
            c_axes[-1].set_xlabel("m/z")
            c_axes[0].text(-0.08, 1.06, "C", transform=c_axes[0].transAxes, fontsize=16, fontweight="bold", ha="right", va="bottom")
            fig.text(0.075, 0.012, f"C: observed peaks above (matched dark), {MODELS[model]['title']} prediction below.", fontsize=6.3,
                     color=STYLE["muted"])
        fig.savefig(path.with_suffix(".pdf"))
        fig.savefig(path.with_suffix(".png"), dpi=300)
        plt.close(fig)
    return shown


# --- report -----------------------------------------------------------------------------------------------------------


def write_csv(rows: list[dict[str, Any]], path: Path) -> None:
    fields = list(dict.fromkeys(k for r in rows for k in r))
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


def fmt(value: Any, spec: str = ".3f") -> str:
    return "–" if value is None else format(value, spec)


METRIC_FORMAT = {"xcorr": ".2f", "hyperscore": ".1f"}  # the fraction metrics keep three decimals


def fmt_metric(value: Any, metric: str) -> str:
    return fmt(value, METRIC_FORMAT.get(metric, ".3f"))


def pct(value: Any) -> str:
    return "–" if value is None else f"{value:.0%}"


def _win(wins: list[dict[str, Any]], model: str, metric: str, group: str, fit: str) -> dict[str, Any] | None:
    return next((x for x in wins if (x["model"], x["metric"], x["disagreement"], x["casanovo_precursor"]) == (model, metric, group, fit)), None)


def _better(w: dict[str, Any] | None) -> str:
    return f"{pct(w['pd_better_fraction'])} / {pct(w['casanovo_better_fraction'])} (n {w['pairs']:,})" if w and w["pairs"] else "–"


def casanovo_coverage(over: list[dict[str, Any]]) -> str:
    count = {r["group"]: r["scans"] for r in over}
    return ("**Limitation: Casanovo's coverage.** The deposited Casanovo results cover only the spectra PD identified: every "
            "prediction has the precursor of a PD PSM and carries PD's peptide as its label. Spectra identified by Casanovo alone "
            f"therefore cannot be shown with these data; the \"Casanovo only\" count ({count.get('casanovo_only', 0):,}) says nothing "
            f"about what Casanovo would find on the {count.get('neither', 0):,} MS2 spectra PD did not identify.")


def results_markdown(joined, unplaced, over, summary, wins, fits, confidence, shown, models, provenance, coverage, candidates) -> str:
    counts = Counter(r["category"] for r in joined)
    shared = sum(counts[c] for c in CATEGORIES)
    il_only = sum(1 for r in joined if r.get("il_only"))
    links = Counter(r["link"] for r in joined if r["link"])
    status = Counter(u["status"] for u in unplaced)
    lines = ["# The same spectra identified by two engines (#206)", "",
             f"Run {provenance['finished']} with proteomics-mcp {provenance['package_version']} (commit {provenance['git_commit']}). "
             f"Annotation and matching settings: the 0.2.0 defaults ({provenance['settings']['annotation']}).", "",
             "Agreement with a search engine is not ground truth: where PD and Casanovo agree, both can still be wrong, and where they "
             "differ the spectrum's support for one peptide over the other is evidence, not proof.", "",
             "## Data and join", "",
             f"*Candidatus* Scalindua brodae, {PRIDE}, run `{RUN}`. Proteome Discoverer (Sequest HT, Percolator) reports "
             f"{len(joined):,} PSMs, one per scan, all at PD's \"High\" confidence. Casanovo reports {provenance['casanovo_predictions']:,} "
             f"predictions ({provenance['casanovo_empty']} empty) and no scan numbers. Spectra: the RAW file in PRIDE, converted with "
             f"ThermoRawFileParser ({fmt(provenance.get('ms2_scans'), ',')} MS2 spectra).", "",
             "A prediction is placed on the scan of the PD PSM with the same precursor (m/z as written, to 5 decimals, and charge) whose "
             "sequence is the prediction's label. The label is PD's identification, so the join never looks at Casanovo's peptide. "
             f"{links.get('linked', 0):,} predictions are placed this way and {links.get('linked (initiator Met)', 0):,} more where PD "
             "reports the protein N-terminal Met as removed and the label keeps it. "
             + "; ".join(f"{v:,} {k}" for k, v in sorted(status.items())) + ("." if status else ""), "",
             casanovo_coverage(over), "",
             "## Overlap", "", "| Scans | Count |", "|---|---|"]
    for r in over:
        if r["group"] != "total":
            lines.append(f"| {('Both: ' + r['label'][0].lower() + r['label'][1:]) if r['group'] == 'both' else r['label']} | {r['scans']:,} |")
    lines += [f"| **Identified by both** | **{shared:,}** |", "",
              "## Agreement on the shared scans", "",
              "Peptides are compared with I and L equal and modifications in UNIMOD form.", "",
              "| Peptides | Scans | Share |", "|---|---|---|"]
    for c, label in CATEGORIES.items():
        lines.append(f"| {label} | {counts[c]:,} | {counts[c] / shared:.1%} |" if shared else f"| {label} | 0 | – |")
    lines += ["", f"{il_only:,} of the agreements differ only in I/L. Spectra a model could not score are left out of that model's "
              "comparisons (coverage below).", ""]
    lines += ["## Metrics by group (median [quartiles])", "",
              "Agreed peptides, and PD's and Casanovo's peptides on the scans where they differ (both scored by the model).", "",
              "| Model | Metric | Same peptide | PD, where they differ | Casanovo, where they differ |", "|---|---|---|---|---|"]
    for model in models:
        for metric in METRICS:
            cells = []
            for group in ("agree", "pd", "casanovo"):
                s = next((x for x in summary if (x["model"], x["metric"], x["group"]) == (model, metric, group)), None)
                cells.append(f"{fmt_metric(s['median'], metric)} [{fmt_metric(s['q1'], metric)}–{fmt_metric(s['q3'], metric)}] (n {s['n']:,})"
                             if s and s["n"] else "–")
            lines.append(f"| {MODELS[model]['title']} | {METRICS[metric]}{' (model-free)' if metric in PREDICTOR_FREE else ''} | " + " | ".join(cells) + " |")
    lines += ["", "## Where they differ: which peptide the spectrum supports", "",
              "Share of scans where the metric is higher for PD's peptide / for Casanovo's peptide (ties are rare).", "",
              "| Model | Metric | Different sequence | Other modifications | All |", "|---|---|---|---|---|"]
    for model in models:
        for metric in METRICS:
            if metric in PREDICTOR_FREE and model != models[0]:
                continue
            cells = []
            for group in ("sequence", "modifications", "all"):
                w = _win(wins, model, metric, group, "any")
                cells.append(_better(w))
            title = "any (model-free)" if metric in PREDICTOR_FREE else MODELS[model]["title"]
            lines.append(f"| {title} | {METRICS[metric]} | " + " | ".join(cells) + " |")
    pd_fit, cn_fit = fits.get("pd", {}), fits.get("casanovo", {})
    lines += ["", f"Precursor mass (within {PRECURSOR_PPM:g} ppm after isotope correction), where they differ: PD's peptide fits on "
              f"{pd_fit.get('fits', 0):,} of {sum(pd_fit.values()):,} scans, Casanovo's on {cn_fit.get('fits', 0):,} of {sum(cn_fit.values()):,}.", "",
              "### Split by whether Casanovo's peptide fits the precursor mass", "",
              "All disagreements; share where the metric is higher for PD's peptide / for Casanovo's. A peptide that does not fit the "
              "precursor is a different molecule from the one isolated, whatever its fragments match.", "",
              "| Model | Metric | Casanovo's peptide fits | Casanovo's peptide does not fit |", "|---|---|---|---|"]
    for model in models:
        for metric in METRICS:
            if metric in PREDICTOR_FREE and model != models[0]:
                continue
            title = "any (model-free)" if metric in PREDICTOR_FREE else MODELS[model]["title"]
            lines.append(f"| {title} | {METRICS[metric]} | {_better(_win(wins, model, metric, 'all', 'fits'))} | "
                         f"{_better(_win(wins, model, metric, 'all', 'does not fit'))} |")
    lines += [""]
    lines += ["## Relation to the engines' own scores", "",
              "Agreement, and among the disagreements the share where the spectrum supports Casanovo's peptide better.", "",
              "| Engine score | Bin | Shared scans | Agreement | Disagreements | " + " | ".join(f"Casanovo better, SA {MODELS[m]['title']}" for m in models)
              + " | Casanovo better, hyperscore |", "|---|---|---|---|---|" + "---|" * (len(models) + 1)]
    for c in confidence:
        cells = [pct(c.get(f"casanovo_better_spectral_angle_{m}")) for m in models] + [pct(c.get("casanovo_better_hyperscore"))]
        lines.append(f"| {c['engine']} {c['score']} | {c['bin']} | {c['scans']:,} | {pct(c['agreement'])} | {c['disagree']:,} | " + " | ".join(cells) + " |")
    lines += ["", "PD's PSMs are all at \"High\" confidence (Percolator q ≤ 0.01), so PEP is the finer measure.", ""]
    lines += ["## High-confidence disagreements: candidates, not conclusions", "",
              f"The {len(candidates):,} disagreements where Casanovo's sequence probability is at least {CANDIDATE_PROBABILITY:g}. They are "
              "candidates for a closer look, not conclusions: a higher spectral angle or hyperscore for Casanovo's peptide does not make it "
              "the correct one, PD's peptide passed Percolator at q ≤ 0.01, and neither engine's peptide was checked against another "
              "search (other modifications, other proteins, chimeric spectra). The rows are in `candidates.csv`.", ""]
    if candidates:
        sa_cols = [m for m in models]
        lines += ["| Scan | PD | Casanovo | Casanovo p | PD PEP | Casanovo fits precursor | "
                  + " | ".join(f"SA {MODELS[m]['title']} PD / Casanovo" for m in sa_cols) + " | Hyperscore PD / Casanovo |",
                  "|---|---|---|---|---|---|" + "---|" * (len(sa_cols) + 1)]
        for c in candidates:
            fit = {True: "yes", False: "no", None: "–"}[c["casanovo_fits_precursor"]]
            cells = [f"{fmt(c.get(f'pd_spectral_angle_{m}'))} / {fmt(c.get(f'casanovo_spectral_angle_{m}'))}" for m in sa_cols]
            cells.append(f"{fmt_metric(c.get('pd_hyperscore'), 'hyperscore')} / {fmt_metric(c.get('casanovo_hyperscore'), 'hyperscore')}")
            lines.append(f"| {c['scan_number']} | `{c['pd_peptidoform']}` | `{c['casanovo_peptidoform']}` | {float(c['casanovo_probability']):.3f} | "
                         f"{fmt(c['pd_pep'], '.1e')} | {fit} | " + " | ".join(cells) + " |")
        n_fit = sum(1 for c in candidates if c["casanovo_fits_precursor"])
        lines += ["", f"Casanovo's peptide fits the precursor on {n_fit:,} of these {len(candidates):,} scans.", ""]
    lines += ["## Coverage", "", "| Model | Candidates scored | Not scored | Why |", "|---|---|---|---|"]
    for c in coverage:
        lines.append(f"| {MODELS[c['model']]['title']} | {c['scored']:,} | {c['not_scored']:,} | {c['reasons'] or '–'} |")
    if shown:
        lines += ["", "## Examples in panel C", ""]
        if "agree" in shown:
            a = shown["agree"]
            lines.append(f"- Agreement: scan {a['scan_number']}, `{a['peptidoform']}`/{a['charge']}+: "
                         + ", ".join(f"{METRICS[m]} {fmt_metric(a.get(m), m)}" for m in METRICS) + ".")
        if "disagree" in shown:
            d = shown["disagree"]
            for role, engine in (("pd", "PD"), ("casanovo", "Casanovo")):
                if role in d:
                    lines.append(f"- Disagreement, scan {d['scan_number']}, {engine} `{d[role]['peptidoform']}`/{d['charge']}+: "
                                 + ", ".join(f"{METRICS[m]} {fmt_metric(d[role].get(m), m)}" for m in METRICS) + ".")
        lines += ["", f"Mirror plots with {MODELS[shown['model']]['title']}; the examples are chosen by a rule (README)."]
    lines += ["", "## Files", "",
              f"- `{FIGURE}.pdf` / `.png`: (A) overlap, (B) spectral-angle distributions, (C) mirror plots",
              "- `joined.csv` (one row per PD PSM with the linked Casanovo prediction and the agreement category), `unplaced.csv` "
              "(predictions without a scan), `overlap.csv`",
              "- `scores.csv` (every candidate, model and metric), `metric_summary.csv`, `disagreements.csv`, `by_confidence.csv`, `coverage.csv`",
              f"- `candidates.csv` (the disagreements at Casanovo probability ≥ {CANDIDATE_PROBABILITY:g}, one row each)",
              "- `spectra.jsonl.gz` (rerun with `--spectra`), `provenance.json`", ""]
    return "\n".join(lines)


_UNREACHABLE = re.compile(r"^(URLError|HTTPError|TimeoutError|timeout|ConnectionError|ConnectionResetError|RemoteDisconnected|"
                          r"IncompleteRead|OSError|socket\.\w+)\b")
_MODIFICATION_REASON = re.compile(r"^modification Prosit 2020 does not take \((.*)\)$")


def reason_group(error: str) -> tuple[str, list[str]]:
    """The group a "not scored" reason belongs to, and its details (the modifications, for that group)."""
    found = _MODIFICATION_REASON.match(error)
    if found:
        return "modification Prosit 2020 does not take", found.group(1).split(", ")
    if _UNREACHABLE.match(error):
        return f"Koina not reachable after {KOINA_TRIES} tries", []
    return re.sub(r"\bgot \d+(\.\d+)?", "got N", error), []  # "got 31" and "got 32" are one reason


def coverage(scores: list[dict[str, Any]], models: list[str]) -> list[dict[str, Any]]:
    out = []
    for model in models:
        rows = [r for r in scores if r["model"] == model]
        failed = [r for r in rows if r.get("error")]
        groups: Counter = Counter()
        details: dict[str, Counter] = defaultdict(Counter)
        for r in failed:
            group, detail = reason_group(r["error"])
            groups[group] += 1
            details[group].update(detail)
        parts = []
        for group, n in groups.most_common():
            detail = ", ".join(f"{k} {v:,}" for k, v in details[group].most_common())
            parts.append(f"{n:,} {group}" + (f" ({detail})" if detail else ""))
        out.append({"model": model, "scored": len(rows) - len(failed), "not_scored": len(failed), "reasons": "; ".join(parts)})
    return out


def provenance_info(args: argparse.Namespace) -> dict[str, Any]:
    info = td.provenance_info(argparse.Namespace(models=args.models, per_dataset=None, bootstrap=None))
    info["settings"] = {"models": {m: MODELS[m] for m in args.models}, "annotation": info["settings"]["annotation"], "seed": SEED,
                        "precursor_ppm": PRECURSOR_PPM, "examples_model": args.mirror_model}
    info["data"] = {"pride": PRIDE, "run": RUN, "pd_table": PD["table"], "casanovo_table": CASANOVO["table"]}
    return info


# --- command line -----------------------------------------------------------------------------------------------------


def parse_args(argv: list[str] | None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--out", type=Path, required=True, help="output folder (created; not inside the repository)")
    parser.add_argument("--cache-dir", type=Path, help="downloads: Zenodo supplement, RAW file, Koina predictions (default OUT/cache)")
    parser.add_argument("--zenodo-zip", type=Path, help="a local copy of the Zenodo supplement.zip (md5-checked)")
    parser.add_argument("--pd-table", type=Path, help="the PD PSM export (default: from the Zenodo supplement)")
    parser.add_argument("--casanovo-table", type=Path, help="the Casanovo predictions (default: from the Zenodo supplement)")
    parser.add_argument("--thermo-raw-parser", help="ThermoRawFileParser executable (else $PROTEOMICS_MCP_THERMORAWFILEPARSER or PATH)")
    parser.add_argument("--spectra", type=Path, help="the spectra of an earlier run (spectra.jsonl.gz) instead of the RAW file")
    parser.add_argument("--models", default=",".join(DEFAULT_MODELS), help=f"comma-separated, from {', '.join(MODELS)} (default {','.join(DEFAULT_MODELS)})")
    parser.add_argument("--mirror-model", help="model of the mirror plots (default prosit if scored, else the first model)")
    parser.add_argument("--examples", help="scans of panel C as AGREE,DISAGREE (default: chosen by rule, see README)")
    parser.add_argument("--workers", type=int, default=6, help="parallel Koina requests (default 6)")
    args = parser.parse_args(argv)
    args.models = [m.strip() for m in args.models.split(",") if m.strip()]
    unknown = [m for m in args.models if m not in MODELS]
    if unknown:
        parser.error(f"unknown model(s): {', '.join(unknown)}")
    args.mirror_model = args.mirror_model or ("prosit" if "prosit" in args.models else args.models[0])
    if args.mirror_model not in args.models:
        parser.error("--mirror-model must be one of --models")
    if args.out.resolve().is_relative_to(REPO_ROOT):
        parser.error("--out must be outside the repository")
    args.cache_dir = args.cache_dir or args.out / "cache"
    return args


def load_tables(args: argparse.Namespace) -> tuple[list[dict[str, Any]], list[dict[str, str]], list[dict[str, Any]]]:
    from proteomics_mcp.tools.workflows import load_candidates_tool

    pd_path, casanovo_path = args.pd_table, args.casanovo_table
    if pd_path is None or casanovo_path is None:
        _, supplement = rm.figures_module().zenodo_supplement(args.zenodo_zip, args.cache_dir)
        pd_path = pd_path or supplement / PD["table"]
        casanovo_path = casanovo_path or supplement / CASANOVO["table"]
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        pd_rows = load_candidates_tool(str(pd_path), adapter=PD["adapter"])
        casanovo_rows = load_candidates_tool(str(casanovo_path), adapter=CASANOVO["adapter"])
    with Path(casanovo_path).open(newline="", encoding="utf-8") as handle:
        casanovo_raw = list(csv.DictReader(handle))
    return pd_rows, casanovo_raw, casanovo_rows


def main(argv: list[str] | None = None) -> int:
    args = parse_args(argv)
    args.out.mkdir(parents=True, exist_ok=True)
    args.cache_dir.mkdir(parents=True, exist_ok=True)
    started = datetime.now(timezone.utc).isoformat(timespec="seconds")
    pd_rows, casanovo_raw, casanovo_rows = load_tables(args)
    links = link(casanovo_raw, pd_rows)
    joined, unplaced = join(pd_rows, casanovo_raw, casanovo_rows, links)
    log(f"PD {len(pd_rows)} PSMs, Casanovo {len(casanovo_raw)} predictions; {sum(1 for r in joined if r['link'])} placed on a scan")
    shared_scans = [r["scan_number"] for r in joined if r["category"] in CATEGORIES]
    if args.spectra:
        spectra, ms2_scans = read_spectra(args.spectra)
    else:
        feather = rm.raw_feather(PD, args.cache_dir, args.thermo_raw_parser)
        spectra, ms2_scans = run_spectra(feather, shared_scans)
        rm.check_raw_against_published("sbrodae_pd", PD, feather, [])
    missing = [s for s in shared_scans if s not in spectra]
    if missing:
        log(f"{len(missing)} shared scans have no spectrum; left out")
    write_spectra(args.out / "spectra.jsonl.gz", {s: spectra[s] for s in shared_scans if s in spectra}, ms2_scans)
    config_path = args.cache_dir / "proteomics_mcp_206.json"  # Koina predictions are cached with the other downloads
    config_path.write_text(json.dumps({"koina_cache_dir": str(args.cache_dir / "koina")}), encoding="utf-8")
    log(f"scoring {len(shared_scans) - len(missing)} shared scans with {', '.join(args.models)}")
    scores = score_all(joined, spectra, args.models, str(config_path), args.workers)
    over = overlap(joined, unplaced, ms2_scans)
    summary = metric_summary(scores, args.models)
    wins = winners(scores, joined, args.models)
    fits = precursor_fit(scores, joined)
    confidence = by_confidence(joined, scores, args.models)
    candidates = candidates_table(joined, scores, args.models)
    cover = coverage(scores, args.models)
    agree_scan, differ_scan = pick_examples(joined, scores, args.mirror_model)
    if args.examples:
        agree_scan, differ_scan = (int(s) for s in args.examples.split(","))
    provenance = provenance_info(args) | {"started": started, "ms2_scans": ms2_scans, "casanovo_predictions": len(casanovo_raw),
                                          "casanovo_empty": len(casanovo_raw) - len(casanovo_rows)}
    shown = plot(joined, over, scores, spectra, args.models, {"model": args.mirror_model, "agree": agree_scan, "disagree": differ_scan},
                 str(config_path), args.out / FIGURE)
    shown["model"] = args.mirror_model
    provenance["finished"] = datetime.now(timezone.utc).isoformat(timespec="seconds")
    provenance["examples"] = {"agree": agree_scan, "disagree": differ_scan}
    write_csv(joined, args.out / "joined.csv")
    write_csv(unplaced or [{"prediction_id": None, "status": None}], args.out / "unplaced.csv")
    write_csv(over, args.out / "overlap.csv")
    write_csv(scores, args.out / "scores.csv")
    write_csv(summary, args.out / "metric_summary.csv")
    write_csv(wins, args.out / "disagreements.csv")
    write_csv(confidence, args.out / "by_confidence.csv")
    write_csv(cover, args.out / "coverage.csv")
    write_csv(candidates or [{"scan_number": None}], args.out / "candidates.csv")
    (args.out / "provenance.json").write_text(json.dumps(provenance, indent=2, default=str), encoding="utf-8")
    (args.out / "results.md").write_text(results_markdown(joined, unplaced, over, summary, wins, fits, confidence, shown, args.models,
                                                          provenance, cover, candidates), encoding="utf-8")
    log(f"done: {args.out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
