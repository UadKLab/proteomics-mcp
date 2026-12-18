# Annotation tolerance and random-match rate (#207)

Input for the annotation defaults of [#202](https://github.com/UadKLab/proteomics-mcp/issues/202).

## Question

When the spectrum annotator labels the peaks of an observed spectrum, how many labels does it give by chance? How
does that depend on the matching tolerance and on the ion families searched? Which tolerance and family set keep the
matches of the correct sequence and drop most of the chance ones?

## Data

Five identification sets from the manuscript's Zenodo supplement ([record 23295902](https://doi.org/10.5281/zenodo.23295902)),
with the spectra from their RAW files in PRIDE:

| Dataset | Identifications (Zenodo `processed/`) | Run (PRIDE) | Spectra from |
|---|---|---|---|
| HeLa, InstaNovo | `hela/instanovo_labelled_kpreds.csv` | PXD044934, `…_DDA_200ng_QC1_Hela_QC` | PRIDE USI |
| *S. brodae*, Proteome Discoverer | `sbrodae/proteome_discoverer_PSMs.xlsx` | PXD044934, `…_1475_Sbrodae` | RAW file, converted here |
| *S. brodae*, Casanovo | `sbrodae/casanovo_predictions.csv` | PXD044934, `…_1475_Sbrodae` | RAW file, converted here |
| Arabidopsis, FragPipe | `arabidopsis/fragpipe_psm.tsv` | PXD014877, `…_ArabidopsisiRT-F5` | PRIDE USI |
| ProteomeTools, MaxQuant | `proteome_tools/maxquant_msms.txt` | PXD010595, `…-3xHCD-1h-R4` | PRIDE USI |

For the *S. brodae* run, PRIDE currently returns MS1 scans for MS2 USIs ([#211](https://github.com/UadKLab/proteomics-mcp/issues/211)).
The script therefore downloads the RAW file (265 MB) and converts it with ThermoRawFileParser, the converter behind
the published mzML files. It then checks that the 10 *S. brodae* spectra in `examples/` come out identical, peak for
peak.

### Which PSMs

Per dataset:

- **The figure PSMs**: Figure 2, Figure 3 A–B and Supplementary Figure 5 A–D, seven PSMs in all. They use the published
  spectra in `examples/`.
- **50 confident PSMs** from the deposited table. The rule:
  1. keep the PSMs that pass the dataset's confidence filter (below);
  2. put them in random order with a fixed seed (`207:<dataset>`);
  3. keep the first PSM of each peptide sequence, so no peptide counts twice;
  4. leave out the figure PSMs' spectra;
  5. take the first 50 whose spectrum is MS2 and whose precursor m/z fits the peptide within 20 ppm (monoisotopic
     peak picked −1 to +3).

| Dataset | Confidence filter |
|---|---|
| HeLa, InstaNovo | prediction equal to its label (the database-search sequence), sequence probability ≥ 0.9 |
| *S. brodae*, Proteome Discoverer | Percolator q-value ≤ 0.01 and PEP ≤ 0.01, HCD, MS2 |
| *S. brodae*, Casanovo | prediction equal to its label (the PD identification), sequence probability ≥ 0.9; spectrum not already among the PD PSMs |
| Arabidopsis, FragPipe | PeptideProphet probability ≥ 0.99, not a decoy |
| ProteomeTools, MaxQuant | PEP ≤ 0.01, not reverse, HCD, FTMS |

Casanovo reports no scan number. A prediction is linked to the PD scan only when its precursor (m/z as written,
charge) occurs exactly once among the predictions and exactly once in the PD export, and the PD sequence is the
prediction's label. This is the same linkage as the published Casanovo examples.

## Method

Each spectrum is annotated with:

- the identified sequence;
- 20 shuffled sequences. Each shuffle keeps the C-terminal residue in place, and every modification moves with its
  residue, so composition and precursor mass stay the same. Terminal modifications stay where they are. The random
  generator is seeded per spectrum.

The annotation uses `proteomics_mcp.core.annotation.annotate_observed_ions` at:

- tolerances of 5, 10, 20 and 50 ppm, and 0.05 Da (the 0.2.0 default);
- two ion-family sets:
  - **A, `all`**: every family the annotator knows (a, a+1, b, c, d, d-alt, x, y, z, z-dot, w, w-alt, immonium, reporter,
    precursor);
  - **B, `a,b,y,immonium,precursor`**: the families expected from HCD (beam-type CID). All five datasets are HCD on
    Orbitrap analyzers. PD and MaxQuant state it per spectrum, and the filters above keep only HCD/FTMS. The HeLa,
    *S. brodae* and Arabidopsis runs are Orbitrap DDA runs with HCD.

Isotope peaks are matched up to +2 and there are no neutral losses, as in the published annotated examples. Fragment
charges run up to the precursor charge − 1 (the annotator's default).

Per dataset, family set and tolerance, the results are:

- **Matched peaks**: the median over spectra, for the correct sequence and for the shuffles (the median of each
  spectrum's 20 shuffles).
- **Recall**: the correct sequence's matched peaks relative to its matches at 0.05 Da with the same family set, pooled
  over spectra.
- **Random-match rate**: the shuffles' matched peaks (per-spectrum median) relative to the correct sequence's, pooled.
- **Matches above chance**: correct − shuffled, pooled, relative to the same under the 0.2.0 default (all families, 0.05 Da).
- **Fragment mass error**: the ppm errors of the correct sequence's monoisotopic b and y matches at 0.05 Da (set B).
  This shows how well calibrated the spectra are, and so how narrow a tolerance can be.

**Decision for #202: 20 ppm with ion families a, b, y, immonium and precursor.** The tolerance stays adjustable.

20 ppm has almost the same random-match rate as 10 ppm: 18–33% against 15–32% across the five datasets, and 59–74% under
the 0.2.0 default. It is also robust to spectra calibrated less well than most of these. The Arabidopsis fragment
errors spread to about ±18 ppm (central 95%), and at 5 ppm that dataset keeps only 88% of its matches above chance.

**Recommendation rule** (the script applies it; `recommendation.json` says whether it agrees with the decision): a
setting qualifies when it meets both conditions below. Of the qualifying settings, the one with the lowest worst-case
random-match rate across datasets is recommended.

- It keeps at least 95% of the 0.2.0 default's matches above chance (correct − shuffled, pooled) in every dataset.
- Its tolerance covers the central 95% of every dataset's correct b/y fragment errors (within ±50 ppm).

Without the calibration condition, the rule would pick 10 ppm; `recommendation.json` also records that.

The rule asked for at first was "the correct sequence keeps ≥ 95% of its 0.05 Da matches". That rule cannot decide.
At 0.05 Da the shuffles match about half as many peaks as the correct sequence, so about half of the correct
sequence's own matches are chance matches too. Every narrower tolerance drops those, and its raw recall stays below
95% even when it keeps every true fragment match. The raw recall is still reported, in the table and in
`summary.csv`.

## Run it

From the repository root, one command (about 10–20 minutes on a laptop, most of it the RAW conversion):

```bash
uv run python analyses/207_random_matches/random_matches.py --out ~/pmcp/analyses/207
```

It needs:

- network access to Zenodo (24 MB) and PRIDE (about 150 spectra, plus the 265 MB RAW file);
- ThermoRawFileParser on `PATH`, in `$PROTEOMICS_MCP_THERMORAWFILEPARSER`, or given with `--thermo-raw-parser`. On
  Linux, `conda install -c bioconda thermorawfileparser` works. On an Apple-silicon Mac the bioconda build cannot load
  the Thermo reader library, so use the BioContainers image through a two-line wrapper that mounts the cache at the
  same path:

  ```sh
  #!/bin/sh
  exec docker run --rm --platform linux/amd64 -v "$CACHE:$CACHE" \
    quay.io/biocontainers/thermorawfileparser:2.0.0.dev--h9ee0642_1 thermorawfileparser "$@"
  ```

  with `$CACHE` the absolute `--cache-dir`.

Options:

- `--cache-dir` keeps the downloads (default `OUT/cache`);
- `--zenodo-zip` uses a local copy of the supplement;
- `--spectra OUT/spectra.jsonl` re-analyses the spectra of an earlier run without network or ThermoRawFileParser.

Everything is written to `--out`, which must be outside the repository:

- `supplementary_figure_207.pdf` (vector) / `.png` (300 dpi), the supplementary figure in the manuscript figures' style:
  - (A) matches above chance vs tolerance per dataset, with 20 ppm marked;
  - (B) random-match rate vs tolerance, all families vs a/b/y/immonium/precursor;
  - (C) the fragment errors of the correct b/y matches per dataset, with ±10 and ±20 ppm bands;
- `caption.md`, a draft caption for it, with this run's numbers;
- `figure_207_random_matches.png` / `.pdf`, all curves per dataset;
- `summary.csv`, `per_spectrum.csv`, `mass_errors.csv`;
- `recommendation.json`;
- `results.md`;
- `spectra.jsonl`;
- `provenance.json` (package version, commit, settings, command).

`tests/test_analysis_207_random_matches.py` runs the script in CI on two published spectra with three shuffles each.
