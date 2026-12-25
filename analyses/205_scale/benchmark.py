"""Run time and peak memory of the batch workflow at 10^4 to 10^6 PSMs (#205).

Each step runs as the package's own tool in a fresh Python process, so its peak resident memory (RSS) is its own:

    load      table loading and normalisation (the adapter step every batch tool starts with)
    predict   build_prediction_batch with local MS2PIP (it loads the table again, then predicts every unique
              peptidoform/charge)
    score     score_from_prediction_batch against the run's spectra (package defaults, current metric profile)
    dashboard build_id_dashboard from the table, the scored table and the spectra
    report    render_dataset_report from the scored table

Inputs are the complete deposited PSM tables of the manuscript's Zenodo supplement (record 23295902) and their spectra,
converted from the RAW files in PRIDE with ThermoRawFileParser. Sets are seeded random samples of table rows, written in
the engine's own format, so loading parses real files:

    1e4        10^4 random rows of one table (Arabidopsis, FragPipe)
    <table>    each complete table: S. brodae/PD 9,068, ProteomeTools/MaxQuant 22,782, HeLa/InstaNovo 46,409,
               Arabidopsis/FragPipe 52,530
    pooled     POOLED: the four complete tables together, 130,789 rows
    1e6        POOLED, RESAMPLED: 10^6 random rows of the four tables, with replacement (each row about 7.6 times)

A pooled set runs as one batch per table (they have different engines and spectra); its time is the sum over the
batches and its peak memory the largest batch's. Koina (Prosit 2020 HCD) is measured once at 10^4, separately: it
depends on the network and the server, not on this machine.

    uv run python analyses/205_scale/benchmark.py --out ~/pmcp/analyses/205 --thermo-raw-parser PATH
"""

from __future__ import annotations

import argparse
import csv
import json
import os
import platform
import shutil
import statistics
import subprocess
import sys
import time
import warnings
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

REPO_ROOT = Path(__file__).resolve().parents[2]
SEED = 205
STEPS = ["load", "predict", "score", "dashboard", "report"]
STEP_TITLES = {"load": "Table loading", "predict": "MS2PIP prediction", "score": "Scoring", "dashboard": "Dashboard", "report": "Dataset report"}
# The four deposited tables with scan numbers. Casanovo's predictions have none, so they cannot be matched to spectra
# in a batch and are left out.
DATASETS: dict[str, dict[str, Any]] = {
    "arabidopsis_fragpipe": {"title": "Arabidopsis, FragPipe", "adapter": "fragpipe", "table": "processed/arabidopsis/fragpipe_psm.tsv",
                             "sep": "\t", "pride": "PXD014877", "raw": "20180905_QX4_JoMu_SA_EASY12-7_uPAC_500ng_ArabidopsisiRT-F5.raw"},
    "hela_instanovo": {"title": "HeLa, InstaNovo", "adapter": "instanovo", "table": "processed/hela/instanovo_raw_kpreds.csv",
                       "sep": ",", "pride": "PXD044934", "raw": "20230606_MK_E1200_MVL_FAIMS_2CV_15cm_70min_0000_DDA_200ng_QC1_Hela_QC.raw",
                       # InstaNovo's table has scan numbers but no run name: the run is given, as the tools allow
                       "options": {"default_experiment_name": "20230606_MK_E1200_MVL_FAIMS_2CV_15cm_70min_0000_DDA_200ng_QC1_Hela_QC"}},
    "proteometools_maxquant": {"title": "ProteomeTools, MaxQuant", "adapter": "maxquant", "table": "processed/proteome_tools/maxquant_msms.txt",
                               "sep": "\t", "pride": "PXD010595", "raw": "01974c_BD1-TUM_missing_first_4_01_01-3xHCD-1h-R4.raw"},
    "sbrodae_pd": {"title": "S. brodae, Proteome Discoverer", "adapter": "proteome_discoverer", "table": "processed/sbrodae/proteome_discoverer_PSMs.xlsx",
                   "sep": None, "pride": "PXD044934", "raw": "20230608_EV_EVO_KK_FAIMS_2CV_Endurance_30SPD_1475_Sbrodae.raw"},
}
SINGLE = "arabidopsis_fragpipe"
# 10^4 random rows of one table; each complete table; the four tables pooled; 10^6 resampled from the pool
DEFAULT_SETS = "1e4:3,sbrodae_pd:3,proteometools_maxquant:3,hela_instanovo:3,arabidopsis_fragpipe:3,pooled:3,1e6:1"
SET_ORDER = ["1e4", "sbrodae_pd", "proteometools_maxquant", "hela_instanovo", "arabidopsis_fragpipe", "full", "pooled", "1e5", "1e6"]
KOINA_MODEL = "Prosit_2020_intensity_HCD"


def log(message: str) -> None:
    print(f"[205 {datetime.now().strftime('%H:%M:%S')}] {message}", file=sys.stderr, flush=True)


# --- worker: one step in its own process -------------------------------------------------------------------------------


def run_step(step: str, spec: dict[str, Any]) -> dict[str, Any]:
    """One step, called in a fresh process; returns what the step reports."""
    warnings.simplefilter("ignore")
    from proteomics_mcp.tools import workflows

    if step == "baseline":
        return {}
    if step == "load":
        frame = workflows._load_candidate_frame(spec["table"], spec["adapter"], **spec.get("options", {}))
        peptides = frame["peptidoform"].astype(str)
        return {"rows": int(len(frame)), "unique_peptidoforms": int(peptides.nunique()),
                "unique_peptidoform_charges": int((peptides + "/" + frame["precursor_charge"].astype(str)).nunique())}
    if step == "predict":
        result = workflows.build_prediction_batch_tool(path=spec["table"], output_prefix=spec["prefix"], spectra_path=spec["spectra"],
                                                       adapter=spec["adapter"], predictor_backend=spec["backend"],
                                                       predictor_model=spec.get("model"), config_path=spec.get("config"), **spec.get("options", {}))
        return {"rows": result.get("input_rows") or result.get("rows"), "unique_predictions": result.get("unique_prediction_requests"),
                "failed": result.get("failed_requests") or result.get("failure_count"), "manifest": result["output_files"]["manifest_json"]}
    if step == "score":
        result = workflows.score_from_prediction_batch_tool(manifest_path=spec["manifest"], spectra_path=spec["spectra"], output_prefix=spec["prefix"])
        manifest = json.loads(Path(result["output_files"]["manifest_json"]).read_text(encoding="utf-8"))
        return {"rows": manifest.get("rows_scored"), "failed": manifest.get("rows_failed"), "scored_csv": result["output_files"]["scored_csv"]}
    if step == "dashboard":
        result = workflows.build_id_dashboard_tool(path=spec["table"], adapter=spec["adapter"], scored_path=spec["scored"], spectra_path=spec["spectra"],
                                                   output_prefix=spec["prefix"], **spec.get("options", {}))
        return {"bytes": Path(result["output_files"]["dashboard_html"]).stat().st_size}
    if step == "report":
        result = workflows.render_dataset_report_tool(scored_path=spec["scored"], output_path=spec["output"])
        return {"bytes": result.get("bytes")}
    raise ValueError(f"unknown step {step}")


def peak_rss_bytes() -> int:
    """This process's peak resident memory so far: getrusage on Linux and macOS, the peak working set on Windows."""
    if sys.platform == "win32":
        import ctypes
        from ctypes import wintypes

        class Counters(ctypes.Structure):
            _fields_ = [("cb", wintypes.DWORD), ("PageFaultCount", wintypes.DWORD), ("PeakWorkingSetSize", ctypes.c_size_t),
                        ("WorkingSetSize", ctypes.c_size_t), ("QuotaPeakPagedPoolUsage", ctypes.c_size_t),
                        ("QuotaPagedPoolUsage", ctypes.c_size_t), ("QuotaPeakNonPagedPoolUsage", ctypes.c_size_t),
                        ("QuotaNonPagedPoolUsage", ctypes.c_size_t), ("PagefileUsage", ctypes.c_size_t), ("PeakPagefileUsage", ctypes.c_size_t)]

        counters = Counters()
        counters.cb = ctypes.sizeof(Counters)
        # 64-bit handles: without these types ctypes passes the pseudo-handle as a 32-bit int and the call fails
        kernel32 = ctypes.WinDLL("kernel32", use_last_error=True)
        kernel32.GetCurrentProcess.restype = wintypes.HANDLE
        kernel32.K32GetProcessMemoryInfo.argtypes = [wintypes.HANDLE, ctypes.POINTER(Counters), wintypes.DWORD]
        kernel32.K32GetProcessMemoryInfo.restype = wintypes.BOOL
        if not kernel32.K32GetProcessMemoryInfo(kernel32.GetCurrentProcess(), ctypes.byref(counters), counters.cb):
            raise OSError(ctypes.get_last_error(), "GetProcessMemoryInfo failed")
        return int(counters.PeakWorkingSetSize)
    import resource

    peak = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return peak if sys.platform == "darwin" else peak * 1024  # bytes on macOS, KiB on Linux


def worker(argv: list[str]) -> int:
    step, spec_path, out_path = argv
    spec = json.loads(Path(spec_path).read_text(encoding="utf-8"))
    started = time.perf_counter()
    report = run_step(step, spec)
    report["call_seconds"] = time.perf_counter() - started
    report["peak_rss_bytes"] = peak_rss_bytes()  # the whole process: interpreter, imports and the step
    Path(out_path).write_text(json.dumps(report), encoding="utf-8")
    return 0


def measure(step: str, spec: dict[str, Any], work: Path) -> dict[str, Any]:
    """Run one step in a child process; wall time, the child's peak RSS and what the step reported."""
    work.mkdir(parents=True, exist_ok=True)
    spec_path, out_path = work / f"{step}.spec.json", work / f"{step}.out.json"
    spec_path.write_text(json.dumps(spec), encoding="utf-8")
    started = time.perf_counter()
    code = subprocess.run([sys.executable, __file__, "--worker", step, str(spec_path), str(out_path)], cwd=str(work), check=False).returncode
    wall = time.perf_counter() - started
    if code != 0:
        raise RuntimeError(f"step {step} failed (exit {code}); spec {spec_path}")
    report = json.loads(out_path.read_text(encoding="utf-8"))
    return {"wall_seconds": wall, "peak_rss_mb": report.pop("peak_rss_bytes") / 2**20, **report}


# --- inputs ------------------------------------------------------------------------------------------------------------


def read_table(path: Path, spec: dict[str, Any]):
    import pandas as pd

    if spec["sep"] is None:
        return pd.read_excel(path)
    return pd.read_csv(path, sep=spec["sep"], low_memory=False, dtype=str, keep_default_na=False)


def write_table(frame, path: Path, spec: dict[str, Any]) -> None:
    if spec["sep"] is None:
        frame.to_excel(path, index=False)
    else:
        frame.to_csv(path, sep=spec["sep"], index=False)


def build_sets(tables: dict[str, Any], wanted: list[str], seed: int, folder: Path, sizes: dict[str, int] | None = None) -> list[dict[str, Any]]:
    """The benchmark sets: per set, the rows of each table it uses, written in the table's own format."""
    import numpy as np
    import pandas as pd

    sizes = {"1e4": 10_000, "1e5": 100_000, "1e6": 1_000_000, **(sizes or {})}
    rng = np.random.default_rng(seed)
    pool = pd.concat([pd.DataFrame({"dataset": name, "row": range(len(frame))}) for name, frame in tables.items()], ignore_index=True)
    sets = []
    for key in wanted:
        if key in tables:
            rows = {key: np.arange(len(tables[key]))}
            label, kind = f"{DATASETS[key]['title']}, complete table", "real"
        elif key == "full":
            rows = {SINGLE: np.arange(len(tables[SINGLE]))}
            label, kind = f"{len(tables[SINGLE]):,} (largest table, complete)", "real"
        elif key == "pooled":
            rows = {name: np.arange(len(frame)) for name, frame in tables.items()}
            label, kind = "POOLED: the complete tables together", "pooled"
        elif key == "1e4":
            rows = {SINGLE: np.sort(rng.choice(len(tables[SINGLE]), sizes["1e4"], replace=False))}
            label, kind = "10^4 (one table, random)", "real"
        elif key in ("1e5", "1e6"):
            n, replace = (sizes["1e5"], False) if key == "1e5" else (sizes["1e6"], True)
            if not replace and n > len(pool):
                raise SystemExit(f"the pooled tables have {len(pool)} PSMs, fewer than {n}")
            picked = pool.iloc[np.sort(rng.choice(len(pool), n, replace=replace))]
            rows = {name: group["row"].to_numpy() for name, group in picked.groupby("dataset")}
            label = "10^5 (POOLED, four tables, random)" if key == "1e5" else "10^6 (POOLED, RESAMPLED with replacement)"
            kind = "pooled" if key == "1e5" else "pooled, resampled"
        else:
            raise SystemExit(f"unknown set {key}")
        target = folder / key
        target.mkdir(parents=True, exist_ok=True)
        parts = {}
        for name, index in rows.items():
            spec = DATASETS[name]
            path = target / f"{name}{Path(spec['table']).suffix}"
            if not path.is_file():
                write_table(tables[name].iloc[index], path, spec)
            parts[name] = {"table": str(path), "rows": int(len(index)), "distinct_rows": int(len(set(index.tolist())))}
        sets.append({"key": key, "label": label, "kind": kind, "psms": sum(p["rows"] for p in parts.values()), "parts": parts})
    return sets


def spectra_tables(cache: Path, parser: str | None, names: list[str]) -> dict[str, Path]:
    """Each run's MS2 spectra as a Feather table, from its RAW file (downloaded to the cache beforehand or here)."""
    import urllib.request

    from proteomics_mcp.core.pride_files import list_pride_files
    from proteomics_mcp.tools.workflows import thermo_raw_to_feather_tool

    out = {}
    for name in names:
        spec = DATASETS[name]
        raw = cache / "raw" / spec["raw"]
        feather = raw.with_suffix(".feather")
        if not feather.is_file():
            if not raw.is_file():
                raw.parent.mkdir(parents=True, exist_ok=True)
                url = next(f["download_url"] for f in list_pride_files(spec["pride"], name_pattern=spec["raw"], limit=0)["files"])
                log(f"downloading {raw.name}")
                partial = raw.with_suffix(".part")
                with urllib.request.urlopen(url, timeout=600) as response, partial.open("wb") as handle:
                    while chunk := response.read(1 << 20):
                        handle.write(chunk)
                partial.replace(raw)
            log(f"converting {raw.name} with ThermoRawFileParser")
            thermo_raw_to_feather_tool(str(raw), str(feather), **({"parser_executable": parser} if parser else {}))
        out[name] = feather
    return out


# --- runs --------------------------------------------------------------------------------------------------------------


def run_set(entry: dict[str, Any], repeat: int, spectra: dict[str, Path], work: Path, backend: str, config: Path | None,
            steps: list[str]) -> list[dict[str, Any]]:
    rows = []
    for name, part in entry["parts"].items():
        spec = DATASETS[name]
        base = work / entry["key"] / f"r{repeat}" / name
        if base.exists():
            shutil.rmtree(base)
        common = {"table": part["table"], "adapter": spec["adapter"], "spectra": str(spectra[name]), "options": spec.get("options", {})}
        state: dict[str, Any] = {}
        for step in steps:
            if step == "load":
                spec_ = common
            elif step == "predict":
                spec_ = {**common, "prefix": str(base / "batch"), "backend": backend, "config": str(config) if config else None,
                         "model": KOINA_MODEL if backend == "koina" else None}
            elif step == "score":
                spec_ = {**common, "manifest": state["manifest"], "prefix": str(base / "scored")}
            elif step == "dashboard":
                spec_ = {**common, "scored": state["scored_csv"], "prefix": str(base / "dashboard")}
            else:
                spec_ = {"scored": state["scored_csv"], "output": str(base / "report.html")}
            log(f"{entry['key']} r{repeat} {name} {step} ({part['rows']:,} rows)")
            result = measure(step, spec_, base / "work")
            state.update({k: v for k, v in result.items() if k in ("manifest", "scored_csv")})
            rows.append({"set": entry["key"], "set_label": entry["label"], "kind": entry["kind"], "psms": entry["psms"], "repeat": repeat,
                         "dataset": name, "dataset_rows": part["rows"], "distinct_rows": part["distinct_rows"], "backend": backend, "step": step,
                         "wall_seconds": round(result["wall_seconds"], 3), "call_seconds": round(result["call_seconds"], 3),
                         "peak_rss_mb": round(result["peak_rss_mb"], 1), "unique_predictions": result.get("unique_predictions"),
                         "failed": result.get("failed"), "output_rows": result.get("rows"), "output_bytes": result.get("bytes"),
                         "unique_peptidoforms": result.get("unique_peptidoforms"), "unique_peptidoform_charges": result.get("unique_peptidoform_charges")})
        if backend != "koina":
            shutil.rmtree(base, ignore_errors=True)  # predictions and scores of 10^6 PSMs take gigabytes; the numbers are recorded
    return rows


def summarise(rows: list[dict[str, Any]]) -> list[dict[str, Any]]:
    """Per set, backend and step: the sum over the set's tables of the call time, per repeat, then median and range over
    repeats; peak memory, the largest over the tables, likewise."""
    from collections import defaultdict

    per_repeat: dict[tuple, dict[str, float]] = defaultdict(lambda: {"seconds": 0.0, "peak": 0.0, "unique": 0, "peptidoforms": 0, "rows": 0})
    meta: dict[tuple, dict[str, Any]] = {}
    for r in rows:
        key = (r["set"], r["backend"], r["step"], r["repeat"])
        agg = per_repeat[key]
        agg["seconds"] += r["call_seconds"]
        agg["peak"] = max(agg["peak"], r["peak_rss_mb"])
        agg["unique"] += int(r["unique_predictions"] or 0)
        agg["peptidoforms"] += int(r.get("unique_peptidoforms") or 0)
        agg["rows"] += int(r.get("output_rows") or 0) if r["step"] == "load" else 0
        meta[key[:3]] = {"set_label": r["set_label"], "kind": r["kind"], "psms": r["psms"]}
    out = []
    for key3, info in meta.items():
        reps = [v for k, v in per_repeat.items() if k[:3] == key3]
        seconds, peaks = [v["seconds"] for v in reps], [v["peak"] for v in reps]
        out.append({"set": key3[0], **info, "backend": key3[1], "step": key3[2], "repeats": len(reps),
                    "seconds_median": round(statistics.median(seconds), 2), "seconds_min": round(min(seconds), 2), "seconds_max": round(max(seconds), 2),
                    "peak_rss_mb_median": round(statistics.median(peaks), 0), "peak_rss_mb_max": round(max(peaks), 0),
                    "seconds_per_1000_psms": round(statistics.median(seconds) / info["psms"] * 1000, 3),
                    "unique_predictions": reps[0]["unique"] or None, "unique_peptidoforms": reps[0]["peptidoforms"] or None,
                    "rows_loaded": reps[0]["rows"] or None})
    # set-level counts, from the first repeat: rows the adapters loaded and unique peptidoforms (load step), unique
    # peptidoform/charge requests that MS2PIP predicted (predict step); summed over a set's tables
    for row in out:
        first = {step: per_repeat.get((row["set"], row["backend"], step, 1), {}) for step in ("load", "predict")}
        row["rows_loaded"] = first["load"].get("rows") or row.get("rows_loaded")
        row["unique_peptidoforms"] = first["load"].get("peptidoforms") or row.get("unique_peptidoforms")
        row["unique_predictions"] = first["predict"].get("unique") or row.get("unique_predictions")
    order = {k: i for i, k in enumerate(SET_ORDER)}
    return sorted(out, key=lambda r: (r["backend"] != "ms2pip", order.get(r["set"], 9), STEPS.index(r["step"])))


# --- figure and text ---------------------------------------------------------------------------------------------------

COLORS = {"load": "#068D9D", "predict": "#B8336A", "score": "#FA824C", "dashboard": "#5F9631", "report": "#9792E3"}


def plot(summary: list[dict[str, Any]], path: Path) -> None:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 10})
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.4), constrained_layout=True)
    rows = [r for r in summary if r["backend"] != "koina"]
    for ax, value, low, high, ylabel in ((axes[0], "seconds_median", "seconds_min", "seconds_max", "Wall time of the step (s)"),
                                         (axes[1], "peak_rss_mb_median", "peak_rss_mb_median", "peak_rss_mb_max", "Peak memory, RSS (MB)")):
        for step in STEPS:
            points = sorted((r for r in rows if r["step"] == step), key=lambda r: r["psms"])
            if not points:
                continue
            x = [r["psms"] for r in points]
            y = [r[value] for r in points]
            ax.plot(x, y, "-o", color=COLORS[step], lw=2, ms=6, label=STEP_TITLES[step])
            ax.fill_between(x, [r[low] for r in points], [r[high] for r in points], color=COLORS[step], alpha=0.15, lw=0)
            ax.annotate(STEP_TITLES[step], (x[-1], y[-1]), xytext=(6, 0), textcoords="offset points", va="center", fontsize=9, color="#334155")
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.set_xlabel("PSMs")
        ax.set_ylabel(ylabel)
        ax.grid(True, which="major", color="#E2E8F0", lw=0.8)
        for side in ("top", "right"):
            ax.spines[side].set_visible(False)
        pooled = [r["psms"] for r in rows if r["kind"] != "real" and r["step"] == "load"]
        for p in pooled:
            ax.axvline(p, color="#94A3B8", lw=0.8, ls=":", zorder=0)
    if axes[0].get_legend_handles_labels()[0]:
        axes[0].legend(frameon=False, loc="upper left", fontsize=9)
    axes[1].text(0.02, 0.98, "dotted: pooled sets (the four tables together; 10^6 resampled with replacement)", transform=axes[1].transAxes, va="top", fontsize=8, color="#64748B")
    for suffix in (".png", ".pdf"):
        fig.savefig(path.with_suffix(suffix), dpi=200)
    plt.close(fig)


def results_markdown(summary: list[dict[str, Any]], sets: list[dict[str, Any]], provenance: dict[str, Any]) -> str:
    hw = provenance["hardware"]
    lines = ["# Run time and peak memory from 10^4 to 10^6 PSMs (#205)", "",
             f"Run {provenance['finished']} with proteomics-mcp {provenance['package_version']} (commit {provenance['git_commit']}, "
             f"git_dirty {provenance['git_dirty']}), MS2PIP {provenance['versions'].get('ms2pip')}, Python {provenance['python']}.", "",
             f"**Hardware:** {hw['cpu']}, {hw['cores']} cores, {hw['ram_gb']:.0f} GB RAM, {hw['os']}. MS2PIP batch prediction used "
             f"{provenance['ms2pip_threads']} threads. The machine was kept awake (caffeinate).", "",
             "## Sets", "", "| Set | PSMs | Tables | Kind |", "|---|---|---|---|"]
    for s in sets:
        parts = ", ".join(f"{DATASETS[n]['title']} {p['rows']:,}" + (f" ({p['distinct_rows']:,} distinct)" if p["distinct_rows"] != p["rows"] else "")
                          for n, p in s["parts"].items())
        lines.append(f"| {s['label']} | {s['psms']:,} | {parts} | {s['kind']} |")
    pool = provenance["pool"]
    lines += ["", f"No deposited table reaches 10^5 PSMs: the largest, Arabidopsis/FragPipe, has {pool['largest']:,} rows, and the four "
              f"tables with scan numbers have {pool['rows']:,} rows together ({pool['by_table']}). Casanovo's predictions have no scan numbers "
              "and are left out. Beyond each complete table, the largest real set is therefore the four tables POOLED (all their rows), and 10^6 a POOLED set RESAMPLED with "
              f"replacement (each row about {pool['resampled'] / pool['rows']:.1f} times on average). Rows the adapters drop (InstaNovo rows without a "
              "prediction) are part of the tables and are counted as read. A pooled set runs as one batch per table; its time is the sum, its memory the "
              "largest batch. Prediction is done once per unique peptidoform and charge, so at 10^6 MS2PIP predicts the unique requests "
              "(column `unique predictions`), while loading, scoring and the reports handle every row.", "",
              f"## Results ({provenance['backend']}, local)", "",
              "Per set: the rows, what the adapters loaded, the unique peptidoforms and the unique peptidoform/charge requests MS2PIP "
              "predicted (summed over a set's tables); then, per step, the median time over the repeats and the peak resident memory "
              "of the step's process. Ranges over repeats are in `summary.csv`.", "",
              "| Set | Rows | Loaded | Unique peptidoforms | Predicted (unique pep./charge) | Repeats | "
              + " | ".join(f"{STEP_TITLES[s]} s (MB)" for s in STEPS) + " |",
              "|---|---|---|---|---|---|" + "---|" * len(STEPS)]
    local = [r for r in summary if r["backend"] != "koina"]
    for key in dict.fromkeys(r["set"] for r in local):
        by_step = {r["step"]: r for r in local if r["set"] == key}
        first = next(iter(by_step.values()))
        cells = [f"{by_step[st]['seconds_median']:,.1f} ({by_step[st]['peak_rss_mb_median']:,.0f})" if st in by_step else "–" for st in STEPS]
        lines.append(f"| {first['set_label']} | {first['psms']:,} | {first['rows_loaded'] or 0:,} | {first['unique_peptidoforms'] or 0:,} | "
                     f"{first['unique_predictions'] or 0:,} | {first['repeats']} | " + " | ".join(cells) + " |")
    lines += ["", "Seconds per 1,000 rows (median):", "", "| Set | " + " | ".join(STEP_TITLES[s] for s in STEPS) + " |",
              "|---|" + "---|" * len(STEPS)]
    for key in dict.fromkeys(r["set"] for r in local):
        by_step = {r["step"]: r for r in local if r["set"] == key}
        first = next(iter(by_step.values()))
        lines.append(f"| {first['set_label']} | " + " | ".join(f"{by_step[st]['seconds_per_1000_psms']:.3f}" if st in by_step else "–" for st in STEPS) + " |")
    koina = [r for r in summary if r["backend"] == "koina"]
    if koina:
        lines += ["", "## Koina (Prosit 2020 HCD), network-dependent", "",
                  "Measured once at 10^4 with an empty prediction cache. The time depends on the network and on Koina's load, not on this machine.", "",
                  "| Set | Step | Time (s) | Peak RSS (MB) |", "|---|---|---|---|"]
        for r in koina:
            lines.append(f"| {r['set_label']} | {STEP_TITLES[r['step']]} | {r['seconds_median']:,.1f} | {r['peak_rss_mb_median']:,.0f} |")
    lines += ["", "## Files", "", "- `benchmark.csv`: every step, table and repeat; `summary.csv`: the table above",
              "- `figure_205_scale.png` / `.pdf`: time and memory against PSMs (log-log)", "- `provenance.json`: hardware, versions, commit, sets, seed", ""]
    return "\n".join(lines)


# --- provenance --------------------------------------------------------------------------------------------------------


def hardware() -> dict[str, Any]:
    def sysctl(key: str) -> str | None:
        try:
            return subprocess.run(["sysctl", "-n", key], capture_output=True, text=True, check=False).stdout.strip() or None
        except OSError:
            return None

    if sys.platform == "darwin":
        cpu, ram = sysctl("machdep.cpu.brand_string"), int(sysctl("hw.memsize") or 0)
        os_name = f"macOS {platform.mac_ver()[0]}"
    elif sys.platform == "win32":
        import ctypes

        class MemoryStatus(ctypes.Structure):
            _fields_ = [("dwLength", ctypes.c_ulong), ("dwMemoryLoad", ctypes.c_ulong), ("ullTotalPhys", ctypes.c_ulonglong),
                        ("ullAvailPhys", ctypes.c_ulonglong), ("ullTotalPageFile", ctypes.c_ulonglong), ("ullAvailPageFile", ctypes.c_ulonglong),
                        ("ullTotalVirtual", ctypes.c_ulonglong), ("ullAvailVirtual", ctypes.c_ulonglong), ("ullAvailExtendedVirtual", ctypes.c_ulonglong)]

        status = MemoryStatus()
        status.dwLength = ctypes.sizeof(MemoryStatus)
        ctypes.windll.kernel32.GlobalMemoryStatusEx(ctypes.byref(status))
        cpu, ram, os_name = platform.processor() or platform.machine(), int(status.ullTotalPhys), platform.platform()
    else:
        cpu, ram = platform.processor() or platform.machine(), os.sysconf("SC_PAGE_SIZE") * os.sysconf("SC_PHYS_PAGES")
        os_name = platform.platform()
    return {"cpu": cpu, "cores": os.cpu_count(), "ram_gb": ram / 2**30, "os": os_name, "machine": platform.machine()}


def provenance_info(args: argparse.Namespace) -> dict[str, Any]:
    from importlib.metadata import version

    def git(*cmd: str) -> str:
        return subprocess.run(["git", *cmd], cwd=REPO_ROOT, capture_output=True, text=True, check=False).stdout.strip()

    versions = {}
    for name in ("proteomics-mcp", "ms2pip", "psm-utils", "pandas", "numpy", "pyarrow", "xgboost"):
        try:
            versions[name] = version(name)
        except Exception:  # noqa: BLE001
            versions[name] = None
    # build_prediction_batch calls MS2PIP with processes=None: MS2PIP 4.2 then leaves RAYON_NUM_THREADS alone, so its
    # Rust threads use every logical core unless the variable is set
    threads = os.environ.get("RAYON_NUM_THREADS") or f"{os.cpu_count()} (rayon default: all logical cores)"
    return {"package_version": versions["proteomics-mcp"], "versions": versions, "python": platform.python_version(),
            "git_commit": git("rev-parse", "HEAD") or None, "git_dirty": bool(git("status", "--porcelain", "--", "src", "analyses")),
            "hardware": hardware(), "ms2pip_threads": threads, "command": " ".join(sys.argv), "seed": args.seed,
            "sets": args.sets, "koina": {"size": args.koina, "model": KOINA_MODEL}, "zenodo_record": "23295902"}


# --- command line ------------------------------------------------------------------------------------------------------


def parse_args(argv: list[str] | None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--out", type=Path, required=True, help="output folder (outside the repository)")
    parser.add_argument("--cache-dir", type=Path, help="Zenodo supplement, RAW files and their Feather tables (default OUT/cache)")
    parser.add_argument("--zenodo-zip", type=Path, help="a local copy of the Zenodo supplement.zip (md5-checked)")
    parser.add_argument("--thermo-raw-parser", help="ThermoRawFileParser executable (else $PROTEOMICS_MCP_THERMORAWFILEPARSER or PATH)")
    parser.add_argument("--sets", default=DEFAULT_SETS, help=f"sets and repeats, e.g. {DEFAULT_SETS} (keys 1e4, full, 1e5, 1e6)")
    parser.add_argument("--koina", action=argparse.BooleanOptionalAction, default=True, help="also measure Koina once at 10^4")
    parser.add_argument("--backend", default="ms2pip", choices=["ms2pip", "mock"], help="local predictor (mock: CI test only)")
    parser.add_argument("--seed", type=int, default=SEED)
    parser.add_argument("--supplement", type=Path, help=argparse.SUPPRESS)  # the CI test passes a tiny supplement folder
    parser.add_argument("--spectra", help=argparse.SUPPRESS)  # JSON {dataset: feather}, for the CI test
    parser.add_argument("--datasets", help=argparse.SUPPRESS)  # comma-separated subset of DATASETS, for the CI test
    parser.add_argument("--set-sizes", help=argparse.SUPPRESS)  # JSON {"1e4": n, ...}, for the CI test
    args = parser.parse_args(argv)
    if args.out.resolve().is_relative_to(REPO_ROOT):
        parser.error("--out must be outside the repository")
    args.cache_dir = args.cache_dir or args.out / "cache"
    args.plan = []
    for item in args.sets.split(","):
        key, _, repeats = item.partition(":")
        args.plan.append((key.strip(), int(repeats or 1)))
    return args


def main(argv: list[str] | None = None) -> int:
    if argv is None and len(sys.argv) > 1 and sys.argv[1] == "--worker":
        return worker(sys.argv[2:])
    args = parse_args(argv)
    args.out.mkdir(parents=True, exist_ok=True)
    started = datetime.now(timezone.utc).isoformat(timespec="seconds")
    if args.supplement:
        supplement = args.supplement
    else:
        sys.path.insert(0, str(REPO_ROOT / "scripts"))
        import regenerate_figures as figures

        _, supplement = figures.zenodo_supplement(args.zenodo_zip, args.cache_dir)
    names = args.datasets.split(",") if args.datasets else list(DATASETS)
    tables = {name: read_table(supplement / DATASETS[name]["table"], DATASETS[name]) for name in names}
    sets = build_sets(tables, [key for key, _ in args.plan], args.seed, args.out / "sets", json.loads(args.set_sizes) if args.set_sizes else None)
    used = sorted({n for s in sets for n in s["parts"]})
    spectra = ({k: Path(v) for k, v in json.loads(args.spectra).items()} if args.spectra
               else spectra_tables(args.cache_dir, args.thermo_raw_parser, used))
    provenance = provenance_info(args) | {"started": started, "set_contents": sets,
                                          "pool": {"rows": sum(len(t) for t in tables.values()), "largest": max(len(t) for t in tables.values()),
                                                   "by_table": ", ".join(f"{DATASETS[n]['title']} {len(t):,}" for n, t in tables.items()),
                                                   "resampled": next((s["psms"] for s in sets if s["key"] == "1e6"), 0)},
                                          "backend": args.backend}
    baseline = measure("baseline", {}, args.out / "work" / "baseline")
    provenance["baseline_import_rss_mb"] = round(baseline["peak_rss_mb"], 1)
    rows: list[dict[str, Any]] = []
    csv_path = args.out / "benchmark.csv"
    for key, repeats in args.plan:
        entry = next(s for s in sets if s["key"] == key)
        for repeat in range(1, repeats + 1):
            rows += run_set(entry, repeat, spectra, args.out / "work", args.backend, None, STEPS)
            write_csv(rows, csv_path)  # after every repeat, so a long run leaves its numbers behind
    if args.koina and args.backend == "ms2pip":
        entry = next((s for s in sets if s["key"] == "1e4"), None)
        if entry:
            koina_cache = args.out / "work" / "koina_cache"
            shutil.rmtree(koina_cache, ignore_errors=True)
            config = args.out / "work" / "koina.json"
            config.parent.mkdir(parents=True, exist_ok=True)
            config.write_text(json.dumps({"koina_cache_dir": str(koina_cache)}), encoding="utf-8")
            rows += run_set(entry, 1, spectra, args.out / "work" / "koina", "koina", config, ["predict"])
            write_csv(rows, csv_path)
    summary = summarise(rows)
    write_csv(summary, args.out / "summary.csv")
    plot(summary, args.out / "figure_205_scale")
    provenance["finished"] = datetime.now(timezone.utc).isoformat(timespec="seconds")
    (args.out / "provenance.json").write_text(json.dumps(provenance, indent=2, default=str), encoding="utf-8")
    (args.out / "results.md").write_text(results_markdown(summary, sets, provenance), encoding="utf-8")
    log(f"done: {args.out}")
    return 0


def write_csv(rows: list[dict[str, Any]], path: Path) -> None:
    fields = list(dict.fromkeys(k for r in rows for k in r))
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    raise SystemExit(main())
