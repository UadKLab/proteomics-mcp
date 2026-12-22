# Run time and peak memory from 10^4 to 10^6 PSMs (#205)

## Question

How long does the batch workflow take, and how much memory does it need, as the number of PSMs grows from 10^4 to
10^6? Which sizes are practical interactively, and which only as batch jobs?

## Data

The complete deposited PSM tables of the manuscript's Zenodo supplement (record 23295902), not their first rows, and
their spectra, converted from the RAW files in PRIDE with ThermoRawFileParser:

| Table | Engine | Rows | RAW file |
|---|---|---|---|
| Arabidopsis | FragPipe | 52,530 | PXD014877, `20180905_QX4_JoMu_SA_EASY12-7_uPAC_500ng_ArabidopsisiRT-F5.raw` (3.4 GB) |
| HeLa | InstaNovo | 46,409 | PXD044934, `20230606_MK_E1200_MVL_FAIMS_2CV_15cm_70min_0000_DDA_200ng_QC1_Hela_QC.raw` |
| ProteomeTools | MaxQuant | 22,782 | PXD010595, `01974c_BD1-TUM_missing_first_4_01_01-3xHCD-1h-R4.raw` |
| *S. brodae* | Proteome Discoverer | 9,068 | PXD044934, `20230608_EV_EVO_KK_FAIMS_2CV_Endurance_30SPD_1475_Sbrodae.raw` |

Casanovo's predictions (9,053) have no scan numbers, so they cannot be matched to spectra in a batch; they are left out.

**No table reaches 10^5 PSMs.** The sets are therefore:

| Set | Rows | Kind |
|---|---|---|
| `1e4` | 10,000 drawn at random from the Arabidopsis/FragPipe table | real |
| `sbrodae_pd`, `proteometools_maxquant`, `hela_instanovo`, `arabidopsis_fragpipe` | each table complete: 9,068, 22,782, 46,409, 52,530 | real |
| `pooled` | the four complete tables together, 130,789 rows | **pooled** |
| `1e6` | 1,000,000 drawn at random from the four tables, with replacement (each row about 7.6 times on average) | **pooled, resampled** |

For every set the script records the rows, the rows the adapters load (InstaNovo rows without a prediction are dropped),
the unique peptidoforms, and the unique peptidoform/charge requests MS2PIP predicts.

Each set is written in each engine's own table format, so loading parses real files. The seed is 205.

## Method

Each step is one of the package's tools, run in a fresh Python process. The step's peak resident memory (RSS) is
its own, measured inside the process (getrusage; the peak working set on Windows). Its time is the tool call's wall time, from inside the process, so
interpreter start and imports are not included; the baseline import RSS is recorded separately.

| Step | Tool | What it does |
|---|---|---|
| `load` | the adapter step every batch tool starts with (`_load_candidate_frame`) | read and normalise the table |
| `predict` | `build_prediction_batch`, local MS2PIP | load the table again, predict each unique peptidoform and charge |
| `score` | `score_from_prediction_batch` | score every row against its spectrum (package defaults, current metric profile) |
| `dashboard` | `build_id_dashboard` | join table, scores and spectra; write the dashboard |
| `report` | `render_dataset_report` | aggregate the scored table; write the report |

- **Pooled sets** run as one batch per table, because the tables have different engines and spectra. A set's time
  is the sum over its batches, and its peak memory the largest batch's.
- **Prediction deduplicates** identical peptidoform/charge requests. At 10^6, therefore, MS2PIP predicts only the
  unique requests (recorded as `unique_predictions`), while loading, scoring and the reports handle every row.
- **Repeats:** three for every set up to `pooled`; one at `1e6`. The table reports the median, `summary.csv` the range.
- **Koina** (Prosit 2020 HCD) is measured once, at `1e4`, with an empty prediction cache. Its time depends on the
  network and on the server, so it is reported separately.
- **Provenance:** hardware (CPU, cores, RAM, OS), the Python and package versions, the commit and `git_dirty`, and
  the number of MS2PIP threads go to `provenance.json`. Run the benchmark from a clean worktree of main, with the
  machine kept awake (`caffeinate -i` on macOS).

## Rerun

```sh
caffeinate -i uv run python analyses/205_scale/benchmark.py --out ~/pmcp/analyses/205 --thermo-raw-parser PATH
```

`--cache-dir` (default `OUT/cache`) holds the Zenodo supplement, the RAW files (about 4.7 GB) and their Feather
tables, and must be outside the repository. ThermoRawFileParser is given as in
`analyses/207_random_matches/README.md`. `--sets 1e4:3,sbrodae_pd:3,proteometools_maxquant:3,hela_instanovo:3,arabidopsis_fragpipe:3,pooled:3,1e6:1` (the default) chooses the sets and repeats, and
`--no-koina` skips Koina.

## Outputs (in `--out`)

| File | Contents |
|---|---|
| `benchmark.csv` | every step, table and repeat: wall and call time, peak RSS, rows, unique predictions |
| `summary.csv` | per set and step: median and range of the time, peak RSS, seconds per 1,000 PSMs |
| `figure_205_scale.png` / `.pdf` | time and memory against PSMs, log-log |
| `results.md` | the numbers in tables, with the sets and hardware |
| `provenance.json` | hardware, versions, commit, `git_dirty`, sets and seed |

`tests/test_analysis_205_scale.py` runs the script on the five published FragPipe PSMs, with the mock predictor and
sets of a few rows.

## Figure 4 from a random subset

R3-M2 also concerns Figure 4, which shows the first 100 PSMs of the FragPipe table. `scripts/regenerate_figures.py
--figure4-seed 205` builds it from 100 PSMs drawn at random (seed 205, kept in source-file order) instead. The
checks against the deposited subset don't apply to such a subset and are skipped.
