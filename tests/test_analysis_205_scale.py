"""analyses/205_scale runs end to end on a tiny input: the five published FragPipe PSMs and their spectra, with the
offline mock predictor and set sizes of a few PSMs (#205)."""

from __future__ import annotations

import csv
import importlib.util
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
_SPEC = importlib.util.spec_from_file_location("benchmark_205", ROOT / "analyses" / "205_scale" / "benchmark.py")
bench = importlib.util.module_from_spec(_SPEC)
_SPEC.loader.exec_module(bench)

FRAGPIPE = ROOT / "examples" / "18_fragpipe_top5"


def _tiny_supplement(tmp_path: Path) -> tuple[Path, Path]:
    from proteomics_mcp.tools.workflows import mgf_to_feather_tool

    payloads = [json.loads(p.read_text(encoding="utf-8")) for p in sorted(FRAGPIPE.glob("*_payload.json"))]
    supplement = tmp_path / "supplement"
    table = supplement / bench.DATASETS["arabidopsis_fragpipe"]["table"]
    table.parent.mkdir(parents=True)
    columns = list(payloads[0]["metrics"]["candidate"]["source_columns"])
    with table.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(columns)
        for payload in payloads:
            source = payload["metrics"]["candidate"]["source_columns"]
            writer.writerow(["" if source.get(c) is None else source.get(c) for c in columns])
    run = payloads[0]["metrics"]["candidate"]["experiment_name"]
    mgf = tmp_path / f"{run}.mgf"
    with mgf.open("w", newline="\n") as handle:
        for payload in payloads:
            o, scan = payload["observed"], payload["metrics"]["candidate"]["scan_number"]
            charge = payload["metrics"]["candidate"]["precursor_charge"]
            handle.write(f"BEGIN IONS\nTITLE={run}.{scan}.{scan}.{charge}\nSCANS={scan}\nRTINSECONDS={o['rt_seconds']!r}\n"
                         f"PEPMASS={o['precursor_mz']!r}\nCHARGE={charge}+\n")
            handle.writelines(f"{mz!r} {i!r}\n" for mz, i in zip(o["mz"], o["intensity"]))
            handle.write("END IONS\n")
    feather = tmp_path / f"{run}.feather"
    mgf_to_feather_tool(str(mgf), str(feather))
    return supplement, feather


def test_runs_on_a_tiny_input(tmp_path):
    supplement, feather = _tiny_supplement(tmp_path)
    out = tmp_path / "out"
    assert bench.main(["--out", str(out), "--supplement", str(supplement), "--spectra", json.dumps({"arabidopsis_fragpipe": str(feather)}),
                       "--datasets", "arabidopsis_fragpipe", "--set-sizes", json.dumps({"1e4": 3, "1e5": 4, "1e6": 12}),
                       "--sets", "1e4:2,arabidopsis_fragpipe:1,pooled:1,1e6:1", "--backend", "mock", "--no-koina"]) == 0
    for name in ("benchmark.csv", "summary.csv", "results.md", "provenance.json", "figure_205_scale.png", "figure_205_scale.pdf"):
        assert (out / name).is_file(), name
    rows = list(csv.DictReader((out / "benchmark.csv").open(encoding="utf-8")))
    assert {r["step"] for r in rows} == set(bench.STEPS)
    assert sum(1 for r in rows if r["set"] == "1e4") == 2 * len(bench.STEPS)  # two repeats
    assert all(float(r["peak_rss_mb"]) > 0 and float(r["call_seconds"]) >= 0 for r in rows)
    scored = [r for r in rows if r["step"] == "score"]
    assert {r["set"]: int(r["dataset_rows"]) for r in scored} == {"1e4": 3, "arabidopsis_fragpipe": 5, "pooled": 5, "1e6": 12}
    resampled = next(r for r in scored if r["set"] == "1e6")
    assert int(resampled["distinct_rows"]) <= 5  # 12 rows drawn with replacement from 5
    summary = list(csv.DictReader((out / "summary.csv").open(encoding="utf-8")))
    assert {(r["set"], r["step"]) for r in summary} == {(s, step) for s in ("1e4", "arabidopsis_fragpipe", "pooled", "1e6") for step in bench.STEPS}
    assert all(r["unique_peptidoforms"] and r["unique_predictions"] and r["rows_loaded"] for r in summary)
    provenance = json.loads((out / "provenance.json").read_text(encoding="utf-8"))
    assert {"git_commit", "git_dirty", "hardware", "versions", "ms2pip_threads", "seed"} <= set(provenance)
    text = (out / "results.md").read_text(encoding="utf-8")
    assert "POOLED" in text and "RESAMPLED" in text and "Hardware" in text
    assert "| Unique peptidoforms |" in text and text.count("POOLED") >= 2
    assert all(r["output_rows"] for r in scored)  # rows scored are recorded


def test_sets_are_seeded():
    import pandas as pd

    tables = {"arabidopsis_fragpipe": pd.DataFrame({"x": range(50)}), "hela_instanovo": pd.DataFrame({"x": range(30)})}
    sizes = {"1e4": 10, "1e5": 40, "1e6": 200}

    def rows(tmp):
        return [{n: p["rows"] for n, p in s["parts"].items()} for s in bench.build_sets(tables, ["1e4", "1e5", "1e6"], 205, tmp, sizes)]

    import tempfile

    with tempfile.TemporaryDirectory() as a, tempfile.TemporaryDirectory() as b:
        assert rows(Path(a)) == rows(Path(b))
