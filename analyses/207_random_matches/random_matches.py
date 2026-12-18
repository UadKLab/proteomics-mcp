"""Annotation tolerance and random-match rate of the spectrum annotator (#207, for the defaults of #202).

Each spectrum is annotated with its identified sequence and with shuffled sequences of the same composition, at five
tolerances and with two sets of ion families. Matches of the shuffled sequences are matches by chance; the question
is which tolerance and family set keep the matches of the correct sequence and drop most of the chance ones.

    uv run python analyses/207_random_matches/random_matches.py --out DIR

See README.md in this folder for the question, the data, the method and the selection rule. Everything is written to
--out (downloads to --cache-dir, by default DIR/cache); nothing is written to the repository.
"""

from __future__ import annotations

import argparse
import importlib.util
import json
import math
import random
import re
import statistics
import sys
import time
import urllib.request
import warnings
from collections import defaultdict
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

REPO_ROOT = Path(__file__).resolve().parents[2]
HERE = Path(__file__).resolve().parent

# --- settings ---------------------------------------------------------------------------------------------------------

TOLERANCES: list[tuple[float, str]] = [(5, "ppm"), (10, "ppm"), (20, "ppm"), (50, "ppm"), (0.05, "Da")]
REFERENCE_TOLERANCE = (0.05, "Da")  # the 0.2.0 default
DEFAULT_SETTING = ("all", "0.05 Da")  # the 0.2.0 annotation of the examples: all families at 0.05 Da
FAMILY_SETS = {
    "all": "all",  # every family the annotator knows: a, a+1, b, c, d, d-alt, x, y, z, z-dot, w, w-alt, immonium, reporter, precursor
    "hcd": "a,b,y,immonium,precursor",  # the families expected from HCD (beam-type CID), the method of all five datasets
}
MAX_ISOTOPE = 2  # as in the published annotated examples (examples/README.md) and in #207
NEUTRAL_LOSSES = False  # as in the published annotated examples
SHUFFLES = 20
PER_DATASET = 50
SEED = 207
RECALL_TARGET = 0.95
PRECURSOR_PPM = 20.0  # a fetched spectrum is used only if its precursor fits the peptide within this (isotope -1..+3)

PROTON = 1.007276466812
WATER = 18.010564684
C13_DELTA = 1.0033548378

# --- datasets ---------------------------------------------------------------------------------------------------------
# Each dataset: the deposited identification table (Zenodo record 23295902), the adapter that reads it, the run in
# PRIDE, where its spectra come from, and the confidence rule for the ~50 extra PSMs (see README.md).

DATASETS: dict[str, dict[str, Any]] = {
    "hela_instanovo": {
        "title": "HeLa, InstaNovo", "adapter": "instanovo", "table": "processed/hela/instanovo_labelled_kpreds.csv",
        "pride": "PXD044934", "run": "20230606_MK_E1200_MVL_FAIMS_2CV_15cm_70min_0000_DDA_200ng_QC1_Hela_QC", "spectra": "usi",
        "rule": "prediction equal to the label (database search), sequence probability >= 0.9",
        "figure_psms": ["fig2"],
    },
    "sbrodae_pd": {
        "title": "S. brodae, Proteome Discoverer", "adapter": "proteome_discoverer", "table": "processed/sbrodae/proteome_discoverer_PSMs.xlsx",
        "pride": "PXD044934", "run": "20230608_EV_EVO_KK_FAIMS_2CV_Endurance_30SPD_1475_Sbrodae", "spectra": "raw",
        "rule": "Percolator q-value <= 0.01 and PEP <= 0.01, HCD, MS2",
        "figure_psms": ["fig3a", "s5c"],
    },
    "sbrodae_casanovo": {
        "title": "S. brodae, Casanovo", "adapter": "casanovo", "table": "processed/sbrodae/casanovo_predictions.csv",
        "pride": "PXD044934", "run": "20230608_EV_EVO_KK_FAIMS_2CV_Endurance_30SPD_1475_Sbrodae", "spectra": "raw",
        "rule": "prediction equal to the label (the PD identification), sequence probability >= 0.9, "
                "scan linked through a precursor (m/z, charge) found once in the PD export and once in the predictions, "
                "spectrum not among the PD PSMs",
        "figure_psms": ["s5d"],
    },
    "arabidopsis_fragpipe": {
        "title": "Arabidopsis, FragPipe", "adapter": "fragpipe", "table": "processed/arabidopsis/fragpipe_psm.tsv",
        "pride": "PXD014877", "run": "20180905_QX4_JoMu_SA_EASY12-7_uPAC_500ng_ArabidopsisiRT-F5", "spectra": "usi",
        "rule": "PeptideProphet probability >= 0.99, not a decoy",
        "figure_psms": ["s5b"],
    },
    "proteometools_maxquant": {
        "title": "ProteomeTools, MaxQuant", "adapter": "maxquant", "table": "processed/proteome_tools/maxquant_msms.txt",
        "pride": "PXD010595", "run": "01974c_BD1-TUM_missing_first_4_01_01-3xHCD-1h-R4", "spectra": "usi",
        "rule": "PEP <= 0.01, not reverse, HCD, FTMS",
        "figure_psms": ["fig3b", "s5a"],
    },
}
PRIDE_FTP = "https://ftp.pride.ebi.ac.uk/pride/data/archive/2025/01/PXD044934"


def log(message: str) -> None:
    print(f"[207] {message}", file=sys.stderr, flush=True)


def figures_module():
    """scripts/regenerate_figures.py: the Zenodo supplement, the figure PSMs and the candidate resolution it uses."""
    spec = importlib.util.spec_from_file_location("regenerate_figures", REPO_ROOT / "scripts" / "regenerate_figures.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


# --- sequences ---------------------------------------------------------------------------------------------------------

_TOKEN = re.compile(r"[A-Z](?:\[[^\]]+\])*")
_NTERM = re.compile(r"^((?:\[[^\]]+\])+)-")
_CTERM = re.compile(r"-((?:\[[^\]]+\])+)$")


def residues(peptidoform: str) -> tuple[str, list[str], str]:
    """(N-terminal modification text, residues each with its modifications, C-terminal modification text)."""
    text = peptidoform.split("/")[0]
    nterm = _NTERM.match(text)
    head = nterm.group(0) if nterm else ""
    text = text[len(head):]
    cterm = _CTERM.search(text)
    tail = cterm.group(0) if cterm else ""
    text = text[: len(text) - len(tail)]
    tokens = _TOKEN.findall(text)
    if "".join(tokens) != text:
        raise ValueError(f"cannot split {peptidoform!r} into residues")
    return head, tokens, tail


def shuffled_sequences(peptidoform: str, count: int, rng: random.Random) -> list[str]:
    """Up to count distinct shuffles of the residues, the C-terminal residue kept in place; every modification moves
    with its residue, so composition and precursor mass are those of the correct sequence. Terminal modifications stay."""
    head, tokens, tail = residues(peptidoform)
    original = head + "".join(tokens) + tail
    body, last = tokens[:-1], tokens[-1:]
    seen: set[str] = {original}
    out: list[str] = []
    for _ in range(count * 50):
        if len(out) == count:
            break
        order = body[:]
        rng.shuffle(order)
        candidate = head + "".join(order + last) + tail
        if candidate not in seen:
            seen.add(candidate)
            out.append(candidate)
    return out


def stripped(peptidoform: str) -> str:
    return "".join(token[0] for token in residues(peptidoform)[1])


def precursor_fits(peptidoform: str, precursor_mz: float | None, charge: int | None) -> bool:
    """Whether the spectrum's precursor m/z is the peptide's at that charge (20 ppm, monoisotopic peak picked -1..+3)."""
    from proteomics_mcp.core.annotation import parse_peptidoform

    if not precursor_mz or not charge:
        return False
    parsed = parse_peptidoform(peptidoform)
    mass = sum(parsed.residue_masses) + parsed.nterm_delta + parsed.cterm_delta + WATER
    for isotope in (-1, 0, 1, 2, 3):
        theoretical = (mass + isotope * C13_DELTA + charge * PROTON) / charge
        if abs(float(precursor_mz) - theoretical) / theoretical * 1e6 <= PRECURSOR_PPM:
            return True
    return False


# --- PSM selection -----------------------------------------------------------------------------------------------------


def _float(value: Any) -> float | None:
    try:
        number = float(value)
    except (TypeError, ValueError):
        return None
    return None if math.isnan(number) else number


def confident(dataset: str, row: dict[str, Any]) -> bool:
    """The confidence rule of each dataset (README.md)."""
    src = row.get("source_columns") or {}
    if dataset == "hela_instanovo":
        return src.get("preds") == src.get("targets") and (row.get("confidence") or 0) >= 0.9
    if dataset == "sbrodae_pd":
        q, pep = _float(src.get("Percolator q-Value")), _float(src.get("Percolator PEP"))
        return (q is not None and q <= 0.01 and pep is not None and pep <= 0.01 and str(src.get("MS Order")) == "MS2"
                and str(src.get("Activation Type", "")).startswith("HCD"))
    if dataset == "sbrodae_casanovo":
        return row.get("peptidoform") == src.get("targets") and (row.get("confidence") or 0) >= 0.9
    if dataset == "arabidopsis_fragpipe":
        probability = _float(src.get("Probability"))
        return probability is not None and probability >= 0.99 and not str(src.get("Protein", "")).startswith("rev_")
    if dataset == "proteometools_maxquant":
        pep = _float(src.get("PEP"))
        return (pep is not None and pep <= 0.01 and str(src.get("Reverse")) != "+" and src.get("Fragmentation") == "HCD"
                and src.get("Mass analyzer") == "FTMS")
    raise KeyError(dataset)


def link_casanovo_scans(casanovo: list[dict[str, Any]], pd_rows: list[dict[str, Any]]) -> dict[str, int]:
    """Casanovo reports no scan. A prediction gets the PD scan when its precursor (m/z text, charge) occurs once among
    the predictions and once in the PD export, and the PD sequence is the prediction's label."""
    def key(mz: Any, charge: Any) -> tuple[str, int]:
        return f"{float(mz):.5f}", int(charge)

    pd_by_key: dict[tuple[str, int], list[dict[str, Any]]] = defaultdict(list)
    for row in pd_rows:
        pd_by_key[key(row["precursor_mz"], row["precursor_charge"])].append(row)
    cn_by_key: dict[tuple[str, int], list[dict[str, Any]]] = defaultdict(list)
    for row in casanovo:
        if row.get("precursor_mz") is not None and row.get("precursor_charge") is not None:
            cn_by_key[key(row["precursor_mz"], row["precursor_charge"])].append(row)
    links = {}
    for k, rows in cn_by_key.items():
        if len(rows) == 1 and len(pd_by_key.get(k, [])) == 1 and pd_by_key[k][0]["peptidoform"] == rows[0]["source_columns"].get("targets"):
            links[str(rows[0]["candidate_id"])] = int(pd_by_key[k][0]["scan_number"])
    return links


def candidate_pool(dataset: str, rows: list[dict[str, Any]], exclude_scans: set[int], rng: random.Random,
                   casanovo_links: dict[str, int] | None = None) -> list[dict[str, Any]]:
    """Confident PSMs in a seeded random order, one per peptide sequence, without the excluded scans."""
    pool = []
    for row in rows:
        if not confident(dataset, row):
            continue
        row = dict(row)
        if dataset == "sbrodae_casanovo":
            scan = (casanovo_links or {}).get(str(row["candidate_id"]))
            if scan is None:
                continue
            row["scan_number"] = scan
        if row.get("scan_number") is None or int(row["scan_number"]) in exclude_scans:
            continue
        pool.append(row)
    pool.sort(key=lambda r: (str(r["candidate_id"])))
    rng.shuffle(pool)
    seen, out = set(), []
    for row in pool:
        sequence = stripped(row["peptidoform"])
        if sequence not in seen:
            seen.add(sequence)
            out.append(row)
    return out


# --- spectra -----------------------------------------------------------------------------------------------------------


def fetch_usi(pride: str, run: str, scan: int, cache: Path, retries: int = 3) -> dict[str, Any] | None:
    """A PRIDE spectrum (cached per scan); None if PRIDE does not serve an MS2 spectrum for it."""
    from proteomics_mcp.tools.workflows import retrieve_usi_spectrum_tool

    path = cache / "usi" / pride / f"{run}.{scan}.json"
    if path.is_file():
        cached = json.loads(path.read_text(encoding="utf-8"))
        return cached or None
    usi = f"mzspec:{pride}:{run}:scan:{scan}"
    for attempt in range(1, retries + 1):
        try:
            spectrum = retrieve_usi_spectrum_tool(usi, "pride", timeout_seconds=60)
        except ValueError as exc:  # not MS2 (#211) or no spectrum: recorded as missing
            log(f"{usi}: {str(exc)[:120]}")
            spectrum = {}
        except Exception as exc:  # noqa: BLE001 - PRIDE times out or answers 5xx now and then; retried
            log(f"{usi}, attempt {attempt}/{retries}: {type(exc).__name__}: {str(exc)[:120]}")
            time.sleep(5 * attempt)
            continue
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(json.dumps(spectrum), encoding="utf-8")
        return spectrum or None
    return None


def raw_feather(dataset: dict[str, Any], cache: Path, parser: str | None) -> Path:
    """The run's MS2 spectra as a Feather table, from the RAW file in PRIDE converted with ThermoRawFileParser."""
    from proteomics_mcp.tools.workflows import thermo_raw_to_feather_tool

    run = dataset["run"]
    feather = cache / "raw" / f"{run}.feather"
    if feather.is_file():
        return feather
    raw = cache / "raw" / f"{run}.raw"
    if not raw.is_file():
        raw.parent.mkdir(parents=True, exist_ok=True)
        log(f"downloading {raw.name} from PRIDE")
        partial = raw.with_suffix(".part")
        with urllib.request.urlopen(f"{PRIDE_FTP}/{raw.name}", timeout=600) as response, partial.open("wb") as handle:
            while chunk := response.read(1 << 20):
                handle.write(chunk)
        partial.replace(raw)
    log(f"converting {raw.name} with ThermoRawFileParser")
    kwargs = {"parser_executable": parser} if parser else {}
    thermo_raw_to_feather_tool(str(raw), str(feather), **kwargs)
    return feather


def collect_spectra(args: argparse.Namespace) -> list[dict[str, Any]]:
    """The figure PSMs (their published spectra, from examples/) and ~N confident PSMs per dataset."""
    from proteomics_mcp.core.spectrum_loader import load_spectrum_from_table
    from proteomics_mcp.tools.workflows import load_candidates_tool

    figures = figures_module()
    cache = args.cache_dir
    _, supplement = figures.zenodo_supplement(args.zenodo_zip, cache)
    tables: dict[str, list[dict[str, Any]]] = {}

    def table(name: str) -> list[dict[str, Any]]:
        if name not in tables:
            spec = DATASETS[name]
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                tables[name] = load_candidates_tool(str(supplement / spec["table"]), adapter=spec["adapter"])
        return tables[name]

    records: list[dict[str, Any]] = []
    figure_scans: dict[str, set[int]] = defaultdict(set)
    for name, spec in DATASETS.items():
        for key in spec["figure_psms"]:
            psm = figures.PSMS[key]
            payload = json.loads((REPO_ROOT / "examples" / psm["payload"]).read_text(encoding="utf-8"))
            candidate = figures.with_published_scan(figures.resolve_candidate(supplement, psm, {}), payload)
            records.append({"dataset": name, "source": "figure", "psm": key, "peptidoform": candidate["peptidoform"],
                            "scan_number": int(candidate["scan_number"]), "spectrum_source": f"examples/{psm['payload']}",
                            "observed": payload["observed"]})
            figure_scans[spec["run"]].add(int(candidate["scan_number"]))

    links = link_casanovo_scans(table("sbrodae_casanovo"), table("sbrodae_pd"))
    log(f"Casanovo: {len(links)} predictions linked to a PD scan")
    feathers: dict[str, Path] = {}
    taken: dict[str, set[int]] = defaultdict(set)  # per run: scans already used (PD before Casanovo, so no spectrum twice)
    for name, spec in DATASETS.items():
        rng = random.Random(f"{SEED}:{name}")
        pool = candidate_pool(name, table(name), figure_scans[spec["run"]] | taken[spec["run"]], rng, links)
        accepted, rejected = 0, []
        for row in pool:
            if accepted == args.per_dataset:
                break
            scan = int(row["scan_number"])
            if spec["spectra"] == "usi":
                observed = fetch_usi(spec["pride"], spec["run"], scan, cache)
                origin = f"mzspec:{spec['pride']}:{spec['run']}:scan:{scan}"
            else:
                if spec["run"] not in feathers:
                    feathers[spec["run"]] = raw_feather(spec, cache, args.thermo_raw_parser)
                observed = load_spectrum_from_table(feathers[spec["run"]], scan_number=scan).model_dump()
                origin = f"{spec['run']}.raw (PRIDE {spec['pride']}), scan {scan}"
            if not observed or not observed.get("mz"):
                rejected.append((scan, "no MS2 spectrum served"))
                continue
            if not precursor_fits(row["peptidoform"], observed.get("precursor_mz"), observed.get("precursor_charge") or row.get("precursor_charge")):
                rejected.append((scan, f"precursor {observed.get('precursor_mz')} z{observed.get('precursor_charge')} does not fit the peptide"))
                continue
            if not observed.get("precursor_charge") and row.get("precursor_charge"):
                observed["precursor_charge"] = int(row["precursor_charge"])
            records.append({"dataset": name, "source": "selected", "psm": str(row["candidate_id"]), "peptidoform": row["peptidoform"],
                            "scan_number": scan, "spectrum_source": origin, "observed": observed})
            taken[spec["run"]].add(scan)
            accepted += 1
        log(f"{name}: {accepted} PSMs selected from {len(pool)} confident peptides; {len(rejected)} skipped")
        for scan, reason in rejected:
            log(f"  skipped scan {scan}: {reason}")
        if spec["spectra"] == "raw":
            check_raw_against_published(name, spec, feathers.get(spec["run"]), records)
    return records


def check_raw_against_published(name: str, spec: dict[str, Any], feather: Path | None, records: list[dict[str, Any]]) -> None:
    """The spectra converted here equal the published ones of the same run (examples/), peak for peak."""
    from proteomics_mcp.core.spectrum_loader import load_spectrum_from_table

    if feather is None:
        return
    folder = "19_proteome_discoverer_top5" if name == "sbrodae_pd" else "23_sbrodae_casanovo_top5"
    for payload_path in sorted((REPO_ROOT / "examples" / folder).glob("*_payload.json")):
        published = json.loads(payload_path.read_text(encoding="utf-8"))["observed"]
        converted = load_spectrum_from_table(feather, scan_number=int(published["scan_number"])).model_dump()
        same = (len(published["mz"]) == len(converted["mz"])
                and all(abs(a - b) < 1e-6 for a, b in zip(published["mz"], converted["mz"]))
                and all(abs(a - b) <= 1e-6 * max(abs(a), 1.0) for a, b in zip(published["intensity"], converted["intensity"])))
        if not same:
            raise SystemExit(f"{payload_path.name}: the spectrum converted from the RAW file differs from the published one")
    log(f"{name}: the converted spectra equal the published ones in examples/{folder}")


# --- annotation --------------------------------------------------------------------------------------------------------


def tolerance_label(tolerance: float, unit: str) -> str:
    return f"{tolerance:g} {unit}"


def annotate_record(record: dict[str, Any], shuffles: int, rng: random.Random) -> tuple[list[dict[str, Any]], list[float]]:
    """Matched peaks of the correct and the shuffled sequences, per family set and tolerance; and the ppm errors of the
    correct sequence's b/y matches (monoisotopic) at 0.05 Da."""
    from proteomics_mcp.core.annotation import annotate_observed_ions
    from proteomics_mcp.models import ObservedSpectrum

    observed = ObservedSpectrum(**record["observed"])
    decoys = shuffled_sequences(record["peptidoform"], shuffles, rng)
    rows, errors = [], []
    for family, ion_types in FAMILY_SETS.items():
        for tolerance, unit in TOLERANCES:
            def count(sequence: str, tolerance: float = tolerance, unit: str = unit, ion_types: str = ion_types) -> dict[str, Any]:
                return annotate_observed_ions(observed, peptidoform=sequence, tolerance=tolerance, tolerance_unit=unit, ion_types=ion_types,
                                              max_isotope=MAX_ISOTOPE, neutral_losses=NEUTRAL_LOSSES)
            correct = count(record["peptidoform"])
            shuffled = [count(sequence)["annotated_peak_count"] for sequence in decoys]
            if family == "hcd" and (tolerance, unit) == REFERENCE_TOLERANCE:
                errors = [m["mz_error_ppm"] for m in correct["matches"] if m["ion_type"] in ("b", "y") and m["isotope"] == 0]
            rows.append({
                "dataset": record["dataset"], "source": record["source"], "psm": record["psm"], "scan_number": record["scan_number"],
                "peptidoform": record["peptidoform"], "peaks": len(observed.mz), "precursor_charge": observed.precursor_charge,
                "family_set": family, "tolerance": tolerance_label(tolerance, unit),
                "correct": correct["annotated_peak_count"], "shuffled_median": statistics.median(shuffled) if shuffled else None,
                "shuffled_min": min(shuffled, default=None), "shuffled_max": max(shuffled, default=None), "shuffles": len(shuffled),
            })
    return rows, errors


# --- summary -----------------------------------------------------------------------------------------------------------


def summarise(per_spectrum: list[dict[str, Any]], errors: dict[str, list[float]]) -> list[dict[str, Any]]:
    """Per dataset, family set and tolerance: median matched peaks (correct, shuffled), the recall of the correct
    sequence relative to 0.05 Da (same family set), the random-match rate (shuffled / correct), and the matches above
    chance (correct - shuffled) kept relative to the 0.2.0 default (all families, 0.05 Da); pooled over spectra."""
    by_key: dict[tuple[str, str, str], list[dict[str, Any]]] = defaultdict(list)
    for row in per_spectrum:
        by_key[(row["dataset"], row["family_set"], row["tolerance"])].append(row)
    reference = tolerance_label(*REFERENCE_TOLERANCE)
    summary = []
    for (dataset, family, tolerance), rows in by_key.items():
        base = {(r["psm"]): r["correct"] for r in by_key[(dataset, family, reference)]}
        default = by_key[(dataset, *DEFAULT_SETTING)]
        default_excess = sum(r["correct"] - (r["shuffled_median"] or 0) for r in default)
        correct = sum(r["correct"] for r in rows)
        shuffled = sum(r["shuffled_median"] or 0 for r in rows)
        per_recall = [r["correct"] / base[r["psm"]] for r in rows if base.get(r["psm"])]
        summary.append({
            "dataset": dataset, "family_set": family, "tolerance": tolerance, "spectra": len(rows),
            "correct_median": statistics.median(r["correct"] for r in rows),
            "shuffled_median": statistics.median(r["shuffled_median"] or 0 for r in rows),
            "recall_vs_0.05Da": correct / sum(base.values()) if sum(base.values()) else None,
            "recall_vs_0.05Da_spectrum_median": statistics.median(per_recall) if per_recall else None,
            "random_match_rate": shuffled / correct if correct else None,
            "above_chance_median": statistics.median(r["correct"] - (r["shuffled_median"] or 0) for r in rows),
            "above_chance_kept_vs_default": (correct - shuffled) / default_excess if default_excess > 0 else None,
        })
    order = {name: i for i, name in enumerate(DATASETS)} | {"all": 0, "hcd": 1}
    tol_order = {tolerance_label(*t): i for i, t in enumerate(TOLERANCES)}
    summary.sort(key=lambda s: (order.get(s["dataset"], 99), order[s["family_set"]], tol_order[s["tolerance"]]))
    return summary


def mass_error_summary(errors: dict[str, list[float]]) -> list[dict[str, Any]]:
    out = []
    for dataset in DATASETS:
        values = sorted(errors.get(dataset, []))
        if not values:
            continue

        def quantile(q: float, values: list[float] = values) -> float:
            return values[min(len(values) - 1, max(0, round(q * (len(values) - 1))))]

        out.append({"dataset": dataset, "matches": len(values), "median_ppm": statistics.median(values),
                    "p2.5_ppm": quantile(0.025), "p25_ppm": quantile(0.25), "p75_ppm": quantile(0.75), "p97.5_ppm": quantile(0.975),
                    **{f"within_{w}ppm": sum(abs(v) <= w for v in values) / len(values) for w in (5, 10, 20, 50)},
                    **central_within(values, 50.0)})
    return out


def central_within(values: list[float], window: float) -> dict[str, float]:
    """Median and central 95% of the errors within +-window ppm: the calibration, without most chance matches."""
    inner = sorted(v for v in values if abs(v) <= window)
    if not inner:
        return {}
    pick = lambda q: inner[min(len(inner) - 1, max(0, round(q * (len(inner) - 1))))]
    return {f"within{window:g}_median_ppm": statistics.median(inner), f"within{window:g}_p2.5_ppm": pick(0.025),
            f"within{window:g}_p97.5_ppm": pick(0.975)}


def recommend(summary: list[dict[str, Any]]) -> dict[str, Any]:
    """The setting with the lowest worst-case random-match rate among those that keep >= 95% of the correct sequence's
    matches above chance (correct - shuffled) of the 0.2.0 default in every dataset.

    The recall relative to 0.05 Da is reported too, but it cannot decide: about half of the correct sequence's matches
    at 0.05 Da are themselves chance matches (its shuffles match nearly as many), so every narrower tolerance loses
    more than 5% of them even when it keeps every true fragment match."""
    by_setting: dict[tuple[str, str], list[dict[str, Any]]] = defaultdict(list)
    for row in summary:
        by_setting[(row["family_set"], row["tolerance"])].append(row)
    candidates = []
    for (family, tolerance), rows in by_setting.items():
        recalls = [r["above_chance_kept_vs_default"] for r in rows if r["above_chance_kept_vs_default"] is not None]
        rates = [r["random_match_rate"] for r in rows if r["random_match_rate"] is not None]
        if recalls and rates:
            candidates.append({"family_set": family, "tolerance": tolerance, "min_above_chance_kept": min(recalls),
                               "min_recall_vs_0.05Da": min(r["recall_vs_0.05Da"] for r in rows), "max_random_match_rate": max(rates),
                               "mean_random_match_rate": statistics.mean(rates)})
    eligible = [c for c in candidates if c["min_above_chance_kept"] >= RECALL_TARGET]
    best = min(eligible, key=lambda c: (c["max_random_match_rate"], c["mean_random_match_rate"])) if eligible else None
    return {"rule": f"keeps >= {RECALL_TARGET:.0%} of the 0.2.0 default's matches above chance in every dataset; "
                    "then the lowest worst-case random-match rate",
            "recommended": best, "candidates": sorted(candidates, key=lambda c: (c["family_set"], c["tolerance"]))}


# --- outputs -----------------------------------------------------------------------------------------------------------


def write_csv(rows: list[dict[str, Any]], path: Path) -> None:
    import pandas as pd

    pd.DataFrame(rows).to_csv(path, index=False, float_format="%.4g")


def plot(summary: list[dict[str, Any]], errors: dict[str, list[float]], path: Path) -> None:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    colors = {"all": "#257de0", "hcd": "#f47230"}  # categorical slots 1 and 2 of the validated default palette
    names = {"all": "all families", "hcd": "a, b, y, immonium, precursor"}
    labels = [tolerance_label(*t) for t in TOLERANCES]
    datasets = [d for d in DATASETS if any(s["dataset"] == d for s in summary)]
    fig, axes = plt.subplots(4, len(datasets), figsize=(3.3 * len(datasets), 11.5), squeeze=False, constrained_layout=True)
    rows = ["matched peaks (median)", "random-match rate\n(shuffled / correct)", "matches above chance,\nvs 0.2.0 default", "b/y fragment error at\n0.05 Da (ppm)"]
    x = list(range(len(labels)))
    for col, dataset in enumerate(datasets):
        for family in FAMILY_SETS:
            series = {s["tolerance"]: s for s in summary if s["dataset"] == dataset and s["family_set"] == family}
            values = lambda key, series=series: [series[t][key] if t in series else math.nan for t in labels]
            axes[0][col].plot(x, values("correct_median"), color=colors[family], lw=2, marker="o", ms=5, label=f"correct, {names[family]}")
            axes[0][col].plot(x, values("shuffled_median"), color=colors[family], lw=2, ls="--", marker="o", ms=5, mfc="white",
                              label=f"shuffled, {names[family]}")
            axes[1][col].plot(x, values("random_match_rate"), color=colors[family], lw=2, marker="o", ms=5)
            axes[2][col].plot(x, values("above_chance_kept_vs_default"), color=colors[family], lw=2, marker="o", ms=5)
        axes[2][col].axhline(RECALL_TARGET, color="#666666", lw=1, ls=":")
        axes[2][col].text(x[0], RECALL_TARGET, f" {RECALL_TARGET:.0%}", va="bottom", fontsize=8, color="#666666")
        n = next(s["spectra"] for s in summary if s["dataset"] == dataset)
        axes[0][col].set_title(f"{DATASETS[dataset]['title']}\n{n} spectra", fontsize=10)
        values = errors.get(dataset, [])
        axes[3][col].hist([v for v in values if abs(v) <= 60], bins=48, range=(-60, 60), color="#666666")
        for w in (10, 20):
            axes[3][col].axvline(-w, color="#999999", lw=0.8, ls=":")
            axes[3][col].axvline(w, color="#999999", lw=0.8, ls=":")
        if values:
            axes[3][col].set_title(f"median {statistics.median(values):+.1f} ppm, n={len(values)}", fontsize=8)
        axes[3][col].set_xlabel("ppm")
        for row in range(3):
            axes[row][col].set_xticks(x, labels, fontsize=8, rotation=30)
            if row < 2:
                axes[row][col].set_ylim(bottom=0)
        axes[2][col].set_ylim(0.7, 1.35)
        for row in range(4):
            axes[row][col].spines[["top", "right"]].set_visible(False)
            axes[row][col].grid(axis="y", color="#e5e5e5", lw=0.6)
            axes[row][col].set_axisbelow(True)
    for row, text in enumerate(rows):
        axes[row][0].set_ylabel(text, fontsize=9)
    handles, legend_labels = axes[0][0].get_legend_handles_labels()
    fig.legend(handles, legend_labels, loc="outside lower center", ncol=4, fontsize=8, frameon=False)
    fig.savefig(path.with_suffix(".png"), dpi=200)
    fig.savefig(path.with_suffix(".pdf"))
    plt.close(fig)


def fmt(value: Any, spec: str = ".2f") -> str:
    return "–" if value is None or (isinstance(value, float) and math.isnan(value)) else format(value, spec)


def results_markdown(summary: list[dict[str, Any]], mass_errors: list[dict[str, Any]], choice: dict[str, Any], records: list[dict[str, Any]],
                     provenance: dict[str, Any]) -> str:
    best = choice["recommended"]
    lines = ["# Annotation tolerance and random-match rate (#207)", "",
             f"Run {provenance['finished']} with proteomics-mcp {provenance['package_version']} (commit {provenance['git_commit']}).", ""]
    counts = defaultdict(lambda: [0, 0])
    for r in records:
        counts[r["dataset"]][0 if r["source"] == "figure" else 1] += 1
    lines += ["## Spectra", "", "| Dataset | Figure PSMs | Selected PSMs | Selection rule |", "|---|---|---|---|"]
    for name, (fig, sel) in counts.items():
        lines.append(f"| {DATASETS[name]['title']} | {fig} | {sel} | {DATASETS[name]['rule']} |")
    lines += ["", "## Recommendation", ""]
    if best:
        rows = [s for s in summary if s["family_set"] == best["family_set"] and s["tolerance"] == best["tolerance"]]
        ref = {s["dataset"]: s for s in summary if s["family_set"] == "all" and s["tolerance"] == tolerance_label(*REFERENCE_TOLERANCE)}
        lines += [f"**{best['tolerance']}, ion families `{FAMILY_SETS[best['family_set']]}`** "
                  f"({choice['rule']}).", "",
                  "| Dataset | Matches above chance, vs 0.2.0 default | Random-match rate | Random-match rate, 0.2.0 default (all, 0.05 Da) "
                  "| Matched peaks, correct / shuffled (median) | Recall vs 0.05 Da |",
                  "|---|---|---|---|---|---|"]
        for s in rows:
            r0 = ref.get(s["dataset"], {})
            lines.append(f"| {DATASETS[s['dataset']]['title']} | {fmt(s['above_chance_kept_vs_default'], '.0%')} | {fmt(s['random_match_rate'], '.1%')} | "
                         f"{fmt(r0.get('random_match_rate'), '.1%')} | {fmt(s['correct_median'], 'g')} / {fmt(s['shuffled_median'], 'g')} | "
                         f"{fmt(s['recall_vs_0.05Da'], '.1%')} |")
        lines += ["", "Why matches above chance: at 0.05 Da the shuffled sequences match about half as many peaks as the correct one, so "
                  "about half of the correct sequence's 0.05 Da matches are chance matches too. A narrower tolerance drops those, so the "
                  f"correct sequence's raw recall relative to 0.05 Da stays below {RECALL_TARGET:.0%} at every ppm tolerance even where every "
                  "true fragment match is kept (table below). The matches above chance (correct − shuffled, pooled) measure what the "
                  "annotation explains beyond chance; above 100% means a setting explains more than the 0.2.0 default."]
    else:
        lines.append(f"No setting keeps >= {RECALL_TARGET:.0%} of the 0.05 Da matches in every dataset.")
    lines += ["", "## All settings", "",
              "Recall: matched peaks of the correct sequence relative to 0.05 Da with the same family set, pooled over spectra. "
              "Random-match rate: matched peaks of the shuffled sequences (median of the shuffles per spectrum) relative to the correct "
              "sequence's, pooled. Above chance: (correct − shuffled) relative to the 0.2.0 default (all families, 0.05 Da), pooled.", "",
              "| Dataset | Families | Tolerance | Correct (median) | Shuffled (median) | Recall | Random-match rate | Above chance vs default |",
              "|---|---|---|---|---|---|---|---|"]
    for s in summary:
        lines.append(f"| {DATASETS[s['dataset']]['title']} | {s['family_set']} | {s['tolerance']} | {fmt(s['correct_median'], 'g')} | "
                     f"{fmt(s['shuffled_median'], 'g')} | {fmt(s['recall_vs_0.05Da'], '.1%')} | {fmt(s['random_match_rate'], '.1%')} | "
                     f"{fmt(s['above_chance_kept_vs_default'], '.0%')} |")
    lines += ["", "## Fragment mass error of the correct b/y matches", "",
              "Monoisotopic b and y matches of the correct sequence at 0.05 Da (families `a,b,y,immonium,precursor`).", "",
              "| Dataset | Matches | Median (ppm) | Central 95% (ppm) | Within ±50 ppm: median, central 95% (ppm) | Within 5 / 10 / 20 ppm |",
              "|---|---|---|---|---|---|"]
    for m in mass_errors:
        lines.append(f"| {DATASETS[m['dataset']]['title']} | {m['matches']} | {m['median_ppm']:+.2f} | {m['p2.5_ppm']:+.1f} to {m['p97.5_ppm']:+.1f} | "
                     f"{m['within50_median_ppm']:+.2f}, {m['within50_p2.5_ppm']:+.1f} to {m['within50_p97.5_ppm']:+.1f} | "
                     f"{m['within_5ppm']:.1%} / {m['within_10ppm']:.1%} / {m['within_20ppm']:.1%} |")
    lines += ["", "## Files", "", "- `figure_207_random_matches.png` / `.pdf`: the curves per dataset",
              "- `summary.csv`: the table above; `per_spectrum.csv`: every spectrum, family set and tolerance",
              "- `mass_errors.csv`, `recommendation.json`, `spectra.jsonl` (the spectra analysed; rerun with `--spectra`), `provenance.json`", ""]
    return "\n".join(lines)


def provenance_info(args: argparse.Namespace) -> dict[str, Any]:
    import subprocess
    from importlib.metadata import version

    try:
        commit = subprocess.run(["git", "rev-parse", "HEAD"], cwd=REPO_ROOT, capture_output=True, text=True, check=False).stdout.strip() or None
        dirty = bool(subprocess.run(["git", "status", "--porcelain", "--", "src", "analyses"], cwd=REPO_ROOT, capture_output=True, text=True,
                                    check=False).stdout.strip())
    except OSError:
        commit, dirty = None, None
    return {"package_version": version("proteomics-mcp"), "git_commit": commit, "git_dirty": dirty, "command": " ".join(sys.argv),
            "settings": {"tolerances": [tolerance_label(*t) for t in TOLERANCES], "family_sets": FAMILY_SETS, "max_isotope": MAX_ISOTOPE,
                         "neutral_losses": NEUTRAL_LOSSES, "shuffles": args.shuffles, "per_dataset": args.per_dataset, "seed": SEED,
                         "recall_target": RECALL_TARGET, "precursor_ppm": PRECURSOR_PPM},
            "zenodo_record": "23295902"}


def parse_args(argv: list[str] | None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--out", type=Path, required=True, help="output folder (created; not inside the repository)")
    parser.add_argument("--cache-dir", type=Path, help="downloads: Zenodo supplement, PRIDE spectra, RAW file (default OUT/cache)")
    parser.add_argument("--zenodo-zip", type=Path, help="a local copy of the Zenodo supplement.zip (md5-checked)")
    parser.add_argument("--thermo-raw-parser", help="ThermoRawFileParser executable (else $PROTEOMICS_MCP_THERMORAWFILEPARSER or PATH)")
    parser.add_argument("--spectra", type=Path, help="analyse these spectra (spectra.jsonl of an earlier run) instead of selecting and fetching")
    parser.add_argument("--per-dataset", type=int, default=PER_DATASET, help=f"PSMs selected per dataset besides the figure PSMs (default {PER_DATASET})")
    parser.add_argument("--shuffles", type=int, default=SHUFFLES, help=f"shuffled sequences per spectrum (default {SHUFFLES})")
    args = parser.parse_args(argv)
    args.out = args.out.expanduser().resolve()
    if args.out == REPO_ROOT or REPO_ROOT in args.out.parents:
        parser.error("--out must be outside the repository")
    args.cache_dir = (args.cache_dir or args.out / "cache").expanduser().resolve()
    if args.zenodo_zip:
        args.zenodo_zip = args.zenodo_zip.expanduser().resolve()
    return args


def main(argv: list[str] | None = None) -> int:
    args = parse_args(argv)
    args.out.mkdir(parents=True, exist_ok=True)
    started = datetime.now(timezone.utc).isoformat(timespec="seconds")
    if args.spectra:
        records = [json.loads(line) for line in args.spectra.read_text(encoding="utf-8").splitlines() if line.strip()]
    else:
        args.cache_dir.mkdir(parents=True, exist_ok=True)
        records = collect_spectra(args)
        with (args.out / "spectra.jsonl").open("w", encoding="utf-8") as handle:
            handle.writelines(json.dumps(r) + "\n" for r in records)
    log(f"annotating {len(records)} spectra x {len(FAMILY_SETS)} family sets x {len(TOLERANCES)} tolerances x {1 + args.shuffles} sequences")
    per_spectrum: list[dict[str, Any]] = []
    errors: dict[str, list[float]] = defaultdict(list)
    for i, record in enumerate(records, 1):
        rows, spectrum_errors = annotate_record(record, args.shuffles, random.Random(f"{SEED}:{record['dataset']}:{record['psm']}"))
        per_spectrum += rows
        errors[record["dataset"]] += spectrum_errors
        if i % 25 == 0:
            log(f"  {i}/{len(records)}")
    summary = summarise(per_spectrum, errors)
    mass_errors = mass_error_summary(errors)
    choice = recommend(summary)
    provenance = provenance_info(args) | {"started": started, "finished": datetime.now(timezone.utc).isoformat(timespec="seconds"),
                                          "spectra": len(records)}
    write_csv(per_spectrum, args.out / "per_spectrum.csv")
    write_csv(summary, args.out / "summary.csv")
    write_csv(mass_errors, args.out / "mass_errors.csv")
    (args.out / "recommendation.json").write_text(json.dumps(choice, indent=2), encoding="utf-8")
    (args.out / "provenance.json").write_text(json.dumps(provenance, indent=2), encoding="utf-8")
    plot(summary, errors, args.out / "figure_207_random_matches")
    (args.out / "results.md").write_text(results_markdown(summary, mass_errors, choice, records, provenance), encoding="utf-8")
    best = choice["recommended"]
    log(f"done: {args.out}; recommended {best and (best['tolerance'], best['family_set'])}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
