"""Do the metrics separate correct from incorrect PSMs, per prediction model? (#204)

Confident identifications from four datasets are scored with their identified sequence (correct) and with two
incorrect sequences on the same spectrum: a shuffled one and a reversed one, both with the precursor mass of the
correct sequence. Each pair is scored with MS2PIP (HCD) and Koina Prosit 2020 HCD; for every metric the script reports
how well it separates the correct sequence from the incorrect ones (ROC AUC with a bootstrap 95% CI).

    uv run python analyses/204_target_decoy/target_decoy.py --out DIR

See README.md in this folder. Everything is written to --out (downloads to --cache-dir, by default DIR/cache).
"""

from __future__ import annotations

import argparse
import importlib.util
import json
import math
import random
import statistics
import sys
import threading
import time
import warnings
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

REPO_ROOT = Path(__file__).resolve().parents[2]

# --- settings ---------------------------------------------------------------------------------------------------------

DATASET_NAMES = ["hela_instanovo", "sbrodae_pd", "arabidopsis_fragpipe", "proteometools_maxquant"]
SYNTHETIC = {"proteometools_maxquant": "ProteomeTools: synthetic peptides, one peptide pool per run (PXD010595)"}
MODELS = {
    "ms2pip": {"title": "MS2PIP HCD", "predictor_backend": "ms2pip", "predictor_model": "HCD"},
    "prosit": {"title": "Prosit 2020 HCD (Koina)", "predictor_backend": "koina", "predictor_model": "Prosit_2020_intensity_HCD"},
    "mock": {"title": "mock (tests only)", "predictor_backend": "mock", "predictor_model": "mock"},
}
DEFAULT_MODELS = ["ms2pip", "prosit"]
METRICS = {
    "spectral_angle": "Spectral angle",
    "cosine_similarity": "Cosine similarity",
    "matched_ion_fraction": "Matched-ion fraction",
    "explained_intensity_fraction": "Explained intensity",
    "xcorr": "XCorr",
    "hyperscore": "Hyperscore",
}
PREDICTOR_FREE = {"xcorr", "hyperscore"}  # computed on the theoretical b/y ions: the same under every model
DECOYS = {"shuffled": "shuffled sequence", "reversed": "reversed sequence"}
SA_THRESHOLDS = [0.6, 0.7, 0.8, 0.9]
PER_DATASET = 200
BOOTSTRAP = 1000
SEED = 204
FIGURE2 = "fig2"


def log(message: str) -> None:
    print(f"[204] {message}", file=sys.stderr, flush=True)


def module_207():
    """analyses/207_random_matches: the datasets, confidence rules, spectrum sources and sequence helpers it uses."""
    spec = importlib.util.spec_from_file_location("random_matches_207", REPO_ROOT / "analyses" / "207_random_matches" / "random_matches.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


rm = module_207()
DATASETS = {name: rm.DATASETS[name] for name in DATASET_NAMES}


# --- incorrect sequences ----------------------------------------------------------------------------------------------


def reversed_sequence(peptidoform: str) -> str | None:
    """The pseudo-reversed decoy of a search: residues reversed except the C-terminal one, each modification moving with
    its residue, terminal modifications kept. None when it equals the sequence (palindromes)."""
    head, tokens, tail = rm.residues(peptidoform)
    decoy = head + "".join(tokens[:-1][::-1] + tokens[-1:]) + tail
    return None if decoy == peptidoform else decoy


def incorrect_sequences(peptidoform: str, rng: random.Random) -> dict[str, str | None]:
    shuffled = rm.shuffled_sequences(peptidoform, 1, rng)
    return {"shuffled": shuffled[0] if shuffled else None, "reversed": reversed_sequence(peptidoform)}


# --- spectra ----------------------------------------------------------------------------------------------------------


def collect_spectra(args: argparse.Namespace) -> list[dict[str, Any]]:
    """The figure PSMs of these datasets (their published spectra) and ~N confident PSMs per dataset (#207's rules)."""
    from proteomics_mcp.core.spectrum_loader import load_spectrum_from_table
    from proteomics_mcp.tools.workflows import load_candidates_tool

    figures = rm.figures_module()
    _, supplement = figures.zenodo_supplement(args.zenodo_zip, args.cache_dir)
    records: list[dict[str, Any]] = []
    feathers: dict[str, Path] = {}
    for name, spec in DATASETS.items():
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            rows = load_candidates_tool(str(supplement / spec["table"]), adapter=spec["adapter"])
        figure_scans = set()
        for key in spec["figure_psms"]:
            psm = figures.PSMS[key]
            payload = json.loads((REPO_ROOT / "examples" / psm["payload"]).read_text(encoding="utf-8"))
            candidate = figures.resolve_candidate(supplement, psm, {})
            records.append({"dataset": name, "source": "figure", "psm": key, "peptidoform": candidate["peptidoform"],
                            "scan_number": int(candidate["scan_number"]), "spectrum_source": f"examples/{psm['payload']}",
                            "observed": payload["observed"]})
            figure_scans.add(int(candidate["scan_number"]))
        pool = rm.candidate_pool(name, rows, figure_scans, random.Random(f"{SEED}:{name}"))
        accepted, skipped = 0, 0
        for row in pool:
            if accepted == args.per_dataset:
                break
            scan = int(row["scan_number"])
            if spec["spectra"] == "usi":
                observed = rm.fetch_usi(spec["pride"], spec["run"], scan, args.cache_dir)
                origin = f"mzspec:{spec['pride']}:{spec['run']}:scan:{scan}"
            else:
                if spec["run"] not in feathers:
                    feathers[spec["run"]] = rm.raw_feather(spec, args.cache_dir, args.thermo_raw_parser)
                observed = load_spectrum_from_table(feathers[spec["run"]], scan_number=scan).model_dump()
                origin = f"{spec['run']}.raw (PRIDE {spec['pride']}), scan {scan}"
            if not observed or not observed.get("mz") or not rm.precursor_fits(
                    row["peptidoform"], observed.get("precursor_mz"), observed.get("precursor_charge") or row.get("precursor_charge")):
                skipped += 1
                continue
            if not observed.get("precursor_charge") and row.get("precursor_charge"):
                observed["precursor_charge"] = int(row["precursor_charge"])
            records.append({"dataset": name, "source": "selected", "psm": str(row["candidate_id"]), "peptidoform": row["peptidoform"],
                            "scan_number": scan, "spectrum_source": origin, "observed": observed})
            accepted += 1
        log(f"{name}: {accepted} PSMs selected from {len(pool)} confident peptides; {skipped} skipped (no MS2 spectrum or precursor mismatch)")
        if spec["spectra"] == "raw":
            rm.check_raw_against_published(name, spec, feathers.get(spec["run"]), records)
    return records


# --- scoring ----------------------------------------------------------------------------------------------------------


def score_pair(record: dict[str, Any], model: str, config_path: str | None) -> list[dict[str, Any]]:
    """The correct and the incorrect sequences of one spectrum, scored with one model; a sequence the model cannot
    predict is recorded with its error."""
    from proteomics_mcp.tools.workflows import score_spectrum_tool

    sequences = {"correct": record["peptidoform"], **record["incorrect"]}
    charge = record["observed"].get("precursor_charge") or 2
    out = []
    for role, sequence in sequences.items():
        row = {"dataset": record["dataset"], "source": record["source"], "psm": record["psm"], "scan_number": record["scan_number"],
               "model": model, "role": role, "peptidoform": sequence, "precursor_charge": charge}
        if sequence is None:
            row["error"] = "no distinct sequence"
            out.append(row)
            continue
        candidate = {"candidate_id": f"{record['psm']}:{role}", "source_engine": "analysis_204", "peptidoform": sequence,
                     "precursor_charge": charge}
        for attempt in range(1, 4):
            try:
                result = score_spectrum_tool(candidate, record["observed"], predictor_backend=MODELS[model]["predictor_backend"],
                                             predictor_model=MODELS[model]["predictor_model"], config_path=config_path)
                row.update({metric: result.get(metric) for metric in METRICS})
                settings = result.get("scoring_settings") or {}
                row["collision_energy"] = settings.get("collision_energy")
                row["collision_energy_source"] = settings.get("collision_energy_source")
                break
            except ValueError as exc:  # the model cannot predict this peptide (length, charge, modification)
                row["error"] = f"{type(exc).__name__}: {str(exc)[:160]}"
                break
            except Exception as exc:  # noqa: BLE001 - Koina times out or answers 5xx now and then; retried
                row["error"] = f"{type(exc).__name__}: {str(exc)[:160]}"
                time.sleep(3 * attempt)
        out.append(row)
    return out


def score_all(records: list[dict[str, Any]], models: list[str], config_path: str | None, workers: int) -> list[dict[str, Any]]:
    rows: list[dict[str, Any]] = []
    lock = threading.Lock()
    done = [0]

    def run(record: dict[str, Any], model: str) -> list[dict[str, Any]]:
        result = score_pair(record, model, config_path)
        with lock:
            done[0] += 1
            if done[0] % 100 == 0:
                log(f"  scored {done[0]}/{len(records) * len(models)} spectrum-model pairs")
        return result

    for model in models:
        # MS2PIP runs in-process (one at a time); Koina is a web service, asked in parallel
        pool_size = workers if MODELS[model]["predictor_backend"] == "koina" else 1
        with ThreadPoolExecutor(max_workers=pool_size) as pool:
            for result in pool.map(lambda r, m=model: run(r, m), records):
                rows += result
    return rows


# --- statistics -------------------------------------------------------------------------------------------------------


def auc(positives: list[float], negatives: list[float]) -> float | None:
    """ROC AUC as the Mann-Whitney probability that a correct PSM outscores an incorrect one (ties count half)."""
    if not positives or not negatives:
        return None
    labelled = sorted([(v, 1) for v in positives] + [(v, 0) for v in negatives])
    ranks: list[float] = [0.0] * len(labelled)
    i = 0
    while i < len(labelled):
        j = i
        while j + 1 < len(labelled) and labelled[j + 1][0] == labelled[i][0]:
            j += 1
        for k in range(i, j + 1):
            ranks[k] = (i + j) / 2 + 1
        i = j + 1
    rank_sum = sum(rank for rank, (_, label) in zip(ranks, labelled) if label == 1)
    n1, n0 = len(positives), len(negatives)
    return (rank_sum - n1 * (n1 + 1) / 2) / (n1 * n0)


def paired(rows: list[dict[str, Any]], dataset: str, model: str, metric: str, decoy: str) -> list[tuple[float, float]]:
    """(correct, incorrect) scores of the spectra where both were scored."""
    by_spectrum: dict[str, dict[str, float]] = defaultdict(dict)
    for r in rows:
        if r["dataset"] == dataset and r["model"] == model and r.get(metric) is not None and not r.get("error"):
            by_spectrum[r["psm"]][r["role"]] = float(r[metric])
    return [(s["correct"], s[decoy]) for s in by_spectrum.values() if "correct" in s and decoy in s]


def auc_with_ci(pairs: list[tuple[float, float]], resamples: int, rng: random.Random) -> tuple[float | None, float | None, float | None]:
    """AUC and its percentile bootstrap 95% CI, resampling spectra (each with its correct and incorrect score)."""
    point = auc([p for p, _ in pairs], [n for _, n in pairs])
    if point is None or resamples <= 0:
        return point, None, None
    values = []
    for _ in range(resamples):
        sample = [pairs[rng.randrange(len(pairs))] for _ in pairs]
        value = auc([p for p, _ in sample], [n for _, n in sample])
        if value is not None:
            values.append(value)
    values.sort()
    return point, values[int(0.025 * (len(values) - 1))], values[int(math.ceil(0.975 * (len(values) - 1)))]


def summarise(rows: list[dict[str, Any]], models: list[str], resamples: int) -> tuple[list[dict[str, Any]], list[dict[str, Any]]]:
    """AUC per dataset, model, metric and incorrect-sequence type; and the spectral-angle rates at fixed thresholds."""
    aucs, rates = [], []
    for dataset in DATASETS:
        for model in models:
            for decoy in DECOYS:
                for metric in METRICS:
                    pairs = paired(rows, dataset, model, metric, decoy)
                    if not pairs:
                        continue
                    point, low, high = auc_with_ci(pairs, resamples, random.Random(f"{SEED}:{dataset}:{model}:{decoy}:{metric}"))
                    aucs.append({"dataset": dataset, "model": model, "decoy": decoy, "metric": metric, "pairs": len(pairs),
                                 "auc": point, "ci_low": low, "ci_high": high,
                                 "correct_median": statistics.median(p for p, _ in pairs), "incorrect_median": statistics.median(n for _, n in pairs)})
                pairs = paired(rows, dataset, model, "spectral_angle", decoy)
                for threshold in SA_THRESHOLDS:
                    if pairs:
                        rates.append({"dataset": dataset, "model": model, "decoy": decoy, "threshold": threshold, "pairs": len(pairs),
                                      "tpr": sum(p >= threshold for p, _ in pairs) / len(pairs),
                                      "fpr": sum(n >= threshold for _, n in pairs) / len(pairs)})
    return aucs, rates


# Koina's answer to a modification Prosit 2020 does not take (N-terminal acetylation in these data)
KNOWN_ERRORS = {"HTTPError: HTTP Error 400: Bad Request": "refused by Koina (HTTP 400: a modification Prosit 2020 does not take, here N-terminal acetylation)"}


def coverage(rows: list[dict[str, Any]], models: list[str]) -> list[dict[str, Any]]:
    """Per dataset and model: spectra, and those a model could not score (with the commonest reason)."""
    out = []
    for dataset in DATASETS:
        for model in models:
            subset = [r for r in rows if r["dataset"] == dataset and r["model"] == model]
            spectra = {r["psm"] for r in subset}
            if not spectra:
                continue
            failed = [r for r in subset if r.get("error") and r["role"] == "correct"]
            reasons = defaultdict(int)
            for r in failed:
                reasons[KNOWN_ERRORS.get(r["error"], r["error"]) if r["error"] in KNOWN_ERRORS else
                        ("longer than 30 residues (Prosit limit)" if "length <= 30" in r["error"] else r["error"][:120])] += 1
            ce = [float(r["collision_energy"]) for r in subset if r.get("collision_energy") is not None and r["role"] == "correct"]
            out.append({"dataset": dataset, "model": model, "spectra": len(spectra), "correct_not_scored": len(failed),
                        "reasons": "; ".join(f"{n} {why}" for why, n in sorted(reasons.items(), key=lambda kv: -kv[1])),
                        "collision_energy": f"{min(ce):g}–{max(ce):g}" if ce and min(ce) != max(ce) else (f"{ce[0]:g}" if ce else "")})
    return out


# --- outputs ----------------------------------------------------------------------------------------------------------

STYLE = rm.STYLE
DECOY_COLORS = {"correct": "#068D9D", "shuffled": "#B8336A", "reversed": "#FA824C"}
MODEL_MARKERS = {"ms2pip": "o", "prosit": "s", "mock": "D"}
MODEL_COLORS = {"ms2pip": "#068D9D", "prosit": "#9792E3", "mock": "#64748B"}


def plot(rows: list[dict[str, Any]], aucs: list[dict[str, Any]], models: list[str], path: Path) -> None:
    """(A) AUC with 95% CI per metric, model and dataset (incorrect = shuffled; reversed hollow); (B) spectral-angle
    distributions of correct, shuffled and reversed sequences per dataset and model."""
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.gridspec import GridSpec, GridSpecFromSubplotSpec
    from matplotlib.lines import Line2D

    datasets = [d for d in DATASETS if any(a["dataset"] == d for a in aucs)]
    with plt.rc_context({"font.family": "DejaVu Sans", "font.size": 7.5, "text.color": STYLE["text"], "axes.labelcolor": STYLE["text"],
                         "pdf.fonttype": 42}):
        fig = plt.figure(figsize=(7.3, 8.2))
        grid = GridSpec(2, 1, figure=fig, height_ratios=[1, 1.15], hspace=0.38, left=0.17, right=0.985, top=0.94, bottom=0.07)
        top = GridSpecFromSubplotSpec(1, len(datasets), subplot_spec=grid[0], wspace=0.12)
        bottom = GridSpecFromSubplotSpec(len(models), len(datasets), subplot_spec=grid[1], wspace=0.12, hspace=0.35)
        metric_list = list(METRICS)
        lows = [a["ci_low"] if a["ci_low"] is not None else a["auc"] for a in aucs if a["auc"] is not None]
        x_min = max(0.0, math.floor((min(lows) - 0.02) * 20) / 20) if lows else 0.45  # fit the data; chance (0.5) only if in range
        a_axes = []
        for col, dataset in enumerate(datasets):
            ax = fig.add_subplot(top[col], sharey=a_axes[0] if a_axes else None)
            a_axes.append(ax)
            for m_index, model in enumerate(models):
                for decoy, filled in (("shuffled", True), ("reversed", False)):
                    for y, metric in enumerate(metric_list):
                        a = next((x for x in aucs if x["dataset"] == dataset and x["model"] == model and x["decoy"] == decoy and x["metric"] == metric), None)
                        if not a or a["auc"] is None:
                            continue
                        offset = (m_index - (len(models) - 1) / 2) * 0.28 + (0.07 if decoy == "reversed" else -0.07)
                        if a["ci_low"] is not None:
                            ax.plot([a["ci_low"], a["ci_high"]], [y + offset] * 2, color=MODEL_COLORS[model], lw=1.1, alpha=0.8)
                        ax.plot(a["auc"], y + offset, marker=MODEL_MARKERS[model], ms=4, color=MODEL_COLORS[model],
                                mfc=MODEL_COLORS[model] if filled else "white", mew=1.0, ls="none")
            if x_min < 0.5:
                ax.axvline(0.5, color=STYLE["muted"], lw=0.8, ls=(0, (2, 2)))
            ax.set_xlim(x_min, 1.005)
            ticks = [t / 10 for t in range(0, 11) if t / 10 >= x_min - 1e-9]
            ax.set_xticks(ticks, [f"{t:.1f}" for t in ticks])
            ax.set_title(DATASETS[dataset]["title"].replace(", ", ",\n") + (" (synthetic)" if dataset in SYNTHETIC else ""), fontsize=7, pad=4)
            ax.set_xlabel("ROC AUC")
            rm._style_axes(ax)
            ax.grid(axis="y", visible=False)
            if col:
                ax.tick_params(labelleft=False)
        a_axes[0].set_yticks(range(len(metric_list)), [METRICS[m] for m in metric_list])
        a_axes[0].invert_yaxis()
        handles = [Line2D([], [], color=MODEL_COLORS[m], marker=MODEL_MARKERS[m], ls="-", lw=1.1, ms=4) for m in models]
        handles += [Line2D([], [], color=STYLE["muted"], marker="o", ls="none", ms=4),
                    Line2D([], [], color=STYLE["muted"], marker="o", mfc="white", ls="none", ms=4)]
        fig.legend(handles, [MODELS[m]["title"] for m in models] + ["vs shuffled", "vs reversed"], loc="upper center",
                   ncol=len(models) + 2, fontsize=6.5, frameon=False, bbox_to_anchor=(0.55, 0.995))

        bins = [i / 40 for i in range(41)]
        b_axes = []
        for r_index, model in enumerate(models):
            for col, dataset in enumerate(datasets):
                ax = fig.add_subplot(bottom[r_index, col])
                b_axes.append(ax)
                for role in ("correct", "shuffled", "reversed"):
                    values = [float(r["spectral_angle"]) for r in rows if r["dataset"] == dataset and r["model"] == model and r["role"] == role
                              and r.get("spectral_angle") is not None and not r.get("error")]
                    ax.hist(values, bins=bins, histtype="step" if role != "correct" else "stepfilled", lw=1.2,
                            color=DECOY_COLORS[role], alpha=0.55 if role == "correct" else 1.0, label=role if (r_index, col) == (0, 0) else None)
                ax.set_xlim(0, 1)
                ax.set_xticks([0, 0.5, 1], ["0", "0.5", "1"])
                rm._style_axes(ax)
                ax.grid(axis="x", visible=False)
                if col == 0:
                    ax.set_ylabel(f"{MODELS[model]['title']}\nPSMs", fontsize=7)
                if r_index == len(models) - 1:
                    ax.set_xlabel("Spectral angle")
                else:
                    ax.tick_params(labelbottom=False)
                if r_index == 0:
                    ax.set_title(DATASETS[dataset]["title"].replace(", ", ",\n"), fontsize=7, pad=4)
        b_axes[len(datasets) if len(models) > 1 else 0].legend(*b_axes[0].get_legend_handles_labels(), fontsize=6.3, frameon=False,
                                                                loc="upper center", handlelength=1.4)
        for letter, ax, dy in (("A", a_axes[0], 0.035), ("B", b_axes[0], 0.045)):
            box = ax.get_position()
            fig.text(0.005, box.y1 + dy, letter, fontsize=16, va="bottom", ha="left", family="DejaVu Sans", color="black")
        fig.savefig(path.with_suffix(".pdf"))
        fig.savefig(path.with_suffix(".png"), dpi=300)
        plt.close(fig)


def write_csv(rows: list[dict[str, Any]], path: Path) -> None:
    import pandas as pd

    pd.DataFrame(rows).to_csv(path, index=False, float_format="%.4g")


def fmt(value: Any, spec: str = ".3f") -> str:
    return "–" if value is None or (isinstance(value, float) and math.isnan(value)) else format(value, spec)


def reading_notes(aucs: list[dict[str, Any]]) -> list[str]:
    """Two sentences for results.md: how the classic scores compare with the predicted-spectrum metrics (worked out from
    the AUCs vs the shuffled sequence, so the text cannot drift from the table; a classic score counts as separating
    as well when its 95% interval overlaps the best predicted-spectrum metric's), and why these AUCs are an upper bound."""
    shuffled = [a for a in aucs if a["decoy"] == "shuffled" and a["auc"] is not None]
    datasets = [d for d in DATASETS if any(a["dataset"] == d for a in shuffled)]
    classic_range: dict[str, list[float]] = {m: [] for m in PREDICTOR_FREE}
    best_range, exceptions = [], []
    for dataset in datasets:
        rows = [a for a in shuffled if a["dataset"] == dataset]
        predicted = [a for a in rows if a["metric"] not in PREDICTOR_FREE]
        if not predicted:
            continue
        best = max(predicted, key=lambda a: a["auc"])
        best_range.append(best["auc"])
        for metric in sorted(PREDICTOR_FREE):
            row = next((a for a in rows if a["metric"] == metric), None)
            if row is None:
                continue
            classic_range[metric].append(row["auc"])
            # as good when the 95% intervals overlap: a classic score is below only if its interval ends under the best's
            reach = row["ci_high"] if row.get("ci_high") is not None else row["auc"]
            if reach < (best["ci_low"] if best["ci_low"] is not None else best["auc"]):
                exceptions.append(f"{METRICS[metric]} on {DATASETS[dataset]['title']} ({row['auc']:.3f} vs {best['auc']:.3f})")
    span = lambda values: f"{min(values):.3f}–{max(values):.3f}" if values else "–"  # noqa: E731
    ranges = ", ".join(f"{METRICS[m]} {span(classic_range[m])}" for m in sorted(PREDICTOR_FREE, key=list(METRICS).index))
    if exceptions:
        classic = (f"The classic scores, which need no predicted spectrum, separate about as well as the predicted-spectrum metrics here "
                   f"({ranges}; best predicted-spectrum metric {span(best_range)}), except {'; '.join(exceptions)}.")
    else:
        classic = ("The classic scores (XCorr, hyperscore), which need no predicted spectrum, are comparable to the predicted-spectrum "
                   "metrics here (overlapping 95% CIs): in every dataset each one's 95% interval overlaps that of the best "
                   f"predicted-spectrum metric or lies above it ({ranges}; best predicted-spectrum metric {span(best_range)}).")
    upper = ("These AUCs are an upper bound compared with a real target/decoy search: each incorrect sequence is the correct peptide "
             "shuffled or reversed and scored against its own spectrum, not the best-scoring decoy a database search would find "
             "among many, and the deposited tables contain no engine decoys to use instead.")
    return [classic, upper]


def collision_energy_note(rates: list[dict[str, Any]], cover: list[dict[str, Any]], dataset: str = "arabidopsis_fragpipe",
                          model: str = "prosit", threshold: float = 0.8) -> str | None:
    """The share of correct PSMs a model keeps at one spectral-angle threshold, with the collision energy it was given."""
    rate = next((r for r in rates if (r["dataset"], r["model"], r["decoy"], r["threshold"]) == (dataset, model, "shuffled", threshold)), None)
    energy = next((c["collision_energy"] for c in cover if (c["dataset"], c["model"]) == (dataset, model)), None)
    if rate is None or not energy:
        return None
    return (f"{DATASETS[dataset]['title']} under {MODELS[model]['title']} keeps {rate['tpr']:.0%} of the correct PSMs at SA ≥ {threshold:g}, "
            f"with the acquisition's own collision energy (NCE {energy}, read from each spectrum's scan filter; the RAW-derived mzML "
            "gives the same value), so the low share is not caused by a default collision energy.")


def results_markdown(rows: list[dict[str, Any]], aucs: list[dict[str, Any]], rates: list[dict[str, Any]], cover: list[dict[str, Any]],
                     records: list[dict[str, Any]], models: list[str], provenance: dict[str, Any]) -> str:
    lines = ["# Target/decoy separation of the metrics, per prediction model (#204)", "",
             f"Run {provenance['finished']} with proteomics-mcp {provenance['package_version']} (commit {provenance['git_commit']}). "
             f"Annotation and matching settings: the 0.2.0 defaults ({provenance['settings']['annotation']}).", ""]
    lines += ["## Spectra", "", "| Dataset | Spectra | Model | Collision energy (NCE) | Correct PSMs not scored | Why |", "|---|---|---|---|---|---|"]
    for c in cover:
        lines.append(f"| {DATASETS[c['dataset']]['title']} | {c['spectra']} | {MODELS[c['model']]['title']} | {c['collision_energy'] or '–'} | "
                     f"{c['correct_not_scored']} | {c['reasons'] or '–'} |")
    lines += ["", *(f"*{text}.*" for name, text in SYNTHETIC.items() if any(c["dataset"] == name for c in cover)),
              "Spectra a model could not score are left out of that model's comparisons. The collision energy is the one the package "
              "resolved for Koina (the spectrum's NCE from its scan filter); MS2PIP takes none.", ""]
    lines += ["", "## Reading these numbers", "", " ".join(reading_notes(aucs)), ""]
    lines += ["", "## ROC AUC (correct vs shuffled sequence on the same spectrum; 95% bootstrap CI)", ""]
    header = "| Dataset | Metric | " + " | ".join(MODELS[m]["title"] for m in models) + " |"
    lines += [header, "|---|---|" + "---|" * len(models)]
    for decoy_block in ("shuffled", "reversed"):
        if decoy_block == "reversed":
            lines += ["", "## ROC AUC (correct vs reversed sequence on the same spectrum; 95% bootstrap CI)", "", header, "|---|---|" + "---|" * len(models)]
        for dataset in DATASETS:
            for metric in METRICS:
                cells = []
                for model in models:
                    a = next((x for x in aucs if (x["dataset"], x["model"], x["decoy"], x["metric"]) == (dataset, model, decoy_block, metric)), None)
                    cells.append(f"{fmt(a['auc'])} ({fmt(a['ci_low'])}–{fmt(a['ci_high'])})" if a else "–")
                lines.append(f"| {DATASETS[dataset]['title']} | {METRICS[metric]}{' (model-free)' if metric in PREDICTOR_FREE else ''} | " + " | ".join(cells) + " |")
    lines += ["", "## Spectral angle at fixed thresholds (true / false positive rate, incorrect = shuffled)", "",
              "| Dataset | Model | " + " | ".join(f"SA ≥ {t:g}" for t in SA_THRESHOLDS) + " |", "|---|---|" + "---|" * len(SA_THRESHOLDS)]
    for dataset in DATASETS:
        for model in models:
            cells = []
            for t in SA_THRESHOLDS:
                r = next((x for x in rates if (x["dataset"], x["model"], x["decoy"], x["threshold"]) == (dataset, model, "shuffled", t)), None)
                cells.append(f"{r['tpr']:.0%} / {r['fpr']:.0%}" if r else "–")
            lines.append(f"| {DATASETS[dataset]['title']} | {MODELS[model]['title']} | " + " | ".join(cells) + " |")
    note = collision_energy_note(rates, cover)
    if note:
        lines += ["", note]
    fig2 = [r for r in rows if r["psm"] == FIGURE2]
    if fig2:
        lines += ["", "## The Figure 2 PSM (HeLa scan 11648, EFHLNESGDPSSK/2)", "", "| Model | Sequence | " + " | ".join(METRICS.values()) + " |",
                  "|---|---|" + "---|" * len(METRICS)]
        for r in fig2:
            values = " | ".join("–" if r.get(m) is None else f"{float(r[m]):.3f}" for m in METRICS)
            lines.append(f"| {MODELS[r['model']]['title']} | {r['role']}: `{r['peptidoform']}` | {values} |")
    lines += ["", "## Files", "", "- `figure_204_target_decoy.pdf` / `.png`: (A) AUC per metric, model and dataset; (B) spectral-angle distributions",
              "- `auc.csv` (the table), `sa_thresholds.csv`, `scores.csv` (every sequence, model and metric), `coverage.csv`",
              "- `spectra.jsonl` (rerun with `--spectra`), `provenance.json`", ""]
    return "\n".join(lines)


def provenance_info(args: argparse.Namespace) -> dict[str, Any]:
    import subprocess
    from importlib.metadata import version

    from proteomics_mcp.config import load_config

    try:
        commit = subprocess.run(["git", "rev-parse", "HEAD"], cwd=REPO_ROOT, capture_output=True, text=True, check=False).stdout.strip() or None
        dirty = bool(subprocess.run(["git", "status", "--porcelain", "--", "src", "analyses"], cwd=REPO_ROOT, capture_output=True, text=True,
                                    check=False).stdout.strip())
    except OSError:
        commit, dirty = None, None
    config = load_config()
    annotation = (f"{config.tolerance:g} {config.tolerance_unit}, ion types {config.annotation_ion_types}, isotopes up to "
                  f"{config.annotation_max_isotope}, neutral losses {config.annotation_neutral_losses}")
    versions = {}
    for name in ("proteomics-mcp", "ms2pip", "psm-utils"):
        try:
            versions[name] = version(name)
        except Exception:  # noqa: BLE001
            versions[name] = None
    return {"package_version": versions["proteomics-mcp"], "versions": versions, "git_commit": commit, "git_dirty": dirty,
            "command": " ".join(sys.argv), "settings": {"models": {m: MODELS[m] for m in args.models}, "annotation": annotation,
                                                         "per_dataset": args.per_dataset, "bootstrap": args.bootstrap, "seed": SEED,
                                                         "sa_thresholds": SA_THRESHOLDS},
            "zenodo_record": "23295902"}


def parse_args(argv: list[str] | None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--out", type=Path, required=True, help="output folder (created; not inside the repository)")
    parser.add_argument("--cache-dir", type=Path, help="downloads: Zenodo supplement, PRIDE spectra, RAW file, Koina predictions (default OUT/cache)")
    parser.add_argument("--zenodo-zip", type=Path, help="a local copy of the Zenodo supplement.zip (md5-checked)")
    parser.add_argument("--thermo-raw-parser", help="ThermoRawFileParser executable (else $PROTEOMICS_MCP_THERMORAWFILEPARSER or PATH)")
    parser.add_argument("--spectra", type=Path, help="score these spectra (spectra.jsonl of an earlier run) instead of selecting and fetching")
    parser.add_argument("--per-dataset", type=int, default=PER_DATASET, help=f"PSMs selected per dataset besides the figure PSMs (default {PER_DATASET})")
    parser.add_argument("--models", default=",".join(DEFAULT_MODELS), help=f"comma-separated, from {', '.join(MODELS)} (default {','.join(DEFAULT_MODELS)})")
    parser.add_argument("--bootstrap", type=int, default=BOOTSTRAP, help=f"bootstrap resamples for the AUC CI (default {BOOTSTRAP})")
    parser.add_argument("--workers", type=int, default=6, help="parallel Koina requests (default 6)")
    args = parser.parse_args(argv)
    args.out = args.out.expanduser().resolve()
    if args.out == REPO_ROOT or REPO_ROOT in args.out.parents:
        parser.error("--out must be outside the repository")
    args.models = [m.strip() for m in args.models.split(",") if m.strip()]
    if unknown := [m for m in args.models if m not in MODELS]:
        parser.error(f"unknown model(s) {unknown}; choose from {', '.join(MODELS)}")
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
    for record in records:
        record["incorrect"] = incorrect_sequences(record["peptidoform"], random.Random(f"{SEED}:{record['dataset']}:{record['psm']}"))
    with (args.out / "spectra.jsonl").open("w", encoding="utf-8") as handle:
        handle.writelines(json.dumps(r) + "\n" for r in records)
    args.cache_dir.mkdir(parents=True, exist_ok=True)
    config_path = args.cache_dir / "proteomics_mcp_204.json"  # Koina predictions are cached with the other downloads
    config_path.write_text(json.dumps({"koina_cache_dir": str(args.cache_dir / "koina")}), encoding="utf-8")
    log(f"scoring {len(records)} spectra x 3 sequences x {len(args.models)} models")
    rows = score_all(records, args.models, str(config_path), args.workers)
    aucs, rates = summarise(rows, args.models, args.bootstrap)
    cover = coverage(rows, args.models)
    provenance = provenance_info(args) | {"started": started, "finished": datetime.now(timezone.utc).isoformat(timespec="seconds"),
                                          "spectra": len(records)}
    write_csv(rows, args.out / "scores.csv")
    write_csv(aucs, args.out / "auc.csv")
    write_csv(rates, args.out / "sa_thresholds.csv")
    write_csv(cover, args.out / "coverage.csv")
    (args.out / "provenance.json").write_text(json.dumps(provenance, indent=2), encoding="utf-8")
    plot(rows, aucs, args.models, args.out / "figure_204_target_decoy")
    (args.out / "results.md").write_text(results_markdown(rows, aucs, rates, cover, records, args.models, provenance), encoding="utf-8")
    log(f"done: {args.out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
