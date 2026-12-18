# Target/decoy separation of the metrics, per prediction model (#204)

## Question

Do the scores proteomics-mcp reports separate correct from incorrect peptide-spectrum matches? How well does each
score do it, and does the answer depend on the prediction model? The scores are spectral angle, cosine similarity,
matched-ion fraction, explained intensity, XCorr and hyperscore. A spectral angle such as 0.8 is often read as "high
confidence". Here we measure how many correct and incorrect PSMs pass such a threshold under each model.

## Data

Four identification sets from the manuscript's Zenodo supplement ([record 23295902](https://doi.org/10.5281/zenodo.23295902)).
The spectra come from PRIDE, and are fetched as in [`../207_random_matches`](../207_random_matches/README.md):

| Dataset | Identifications (Zenodo `processed/`) | Spectra |
|---|---|---|
| HeLa, InstaNovo | `hela/instanovo_labelled_kpreds.csv` | PXD044934, PRIDE USI |
| *S. brodae*, Proteome Discoverer | `sbrodae/proteome_discoverer_PSMs.xlsx` | PXD044934, RAW file converted with ThermoRawFileParser |
| Arabidopsis, FragPipe | `arabidopsis/fragpipe_psm.tsv` | PXD014877, PRIDE USI |
| ProteomeTools, MaxQuant | `proteome_tools/maxquant_msms.txt` | PXD010595, PRIDE USI |

**ProteomeTools is synthetic:** each run measures a pool of synthetic peptides. Its spectra are cleaner and its
identifications more certain than those of a biological sample, so its numbers are a best case.

### Which PSMs (selection rule)

Per dataset:

- **The figure PSMs**, with their published spectra from `examples/`. These are Figure 2 (HeLa), Figure 3 A–B and
  Supplementary Figure 5 A–C.
- **200 confident PSMs**. The confidence filters are #207's, listed in [its README](../207_random_matches/README.md#which-psms):
  1. keep the PSMs that pass the dataset's filter;
  2. put them in random order with a fixed seed (`204:<dataset>`);
  3. keep one PSM per peptide sequence;
  4. leave out the figure PSMs' spectra;
  5. take the first 200 whose spectrum is MS2 and whose precursor m/z fits the peptide within 20 ppm.

  A spectrum PRIDE fails to serve after three attempts is skipped and replaced by the next PSM. Fetched spectra are
  cached, and `spectra.jsonl` keeps the exact set, so a rerun with the same cache or `--spectra` scores the same PSMs.

### Correct and incorrect PSMs

Each spectrum is scored with three sequences, so correct and incorrect PSMs share the same spectra:

- **correct**: the identified sequence;
- **shuffled**: one shuffle of its residues;
- **reversed**: the pseudo-reversed sequence a target-decoy search uses, with the residues reversed except the last.

Both incorrect sequences keep the C-terminal residue and move each modification with its residue, so they have the
same composition and precursor mass as the correct sequence. A palindromic peptide has no distinct reversed sequence
and is left out of that comparison.

The deposited tables hold no engine decoys: MaxQuant's `msms.txt` has no reverse hits, and FragPipe's `psm.tsv` has no
decoy proteins. So the reversed sequence on the same spectrum stands in for a decoy search. A real decoy search would
pick each spectrum's best decoy among many, and so would score higher than one fixed decoy. These AUCs are therefore
an upper bound on the separation from search decoys.

## Method

Every sequence is scored with `score_spectrum` (`proteomics_mcp.tools.workflows.score_spectrum_tool`), under two models:

- **MS2PIP**, model HCD, local;
- **Prosit 2020 HCD** (`Prosit_2020_intensity_HCD`), served by Koina.

The collision energy for Koina is the one the package resolves itself: the spectrum's NCE when the scan header gives
it, else the config default. Annotation and matching use the 0.2.0 defaults, which are still the package defaults:
0.05 Da, b and y ions, isotopes up to +1, no neutral losses, metric profile `v2`. `provenance.json` records them.

XCorr and hyperscore are computed on the theoretical b/y ions, not on the prediction, so they are the same under both
models. A sequence a model cannot predict is recorded with its error in `scores.csv`, and that spectrum is left out of
the model's comparisons. Prosit cannot predict sequences over 30 residues or charges above 6, and Koina refuses modifications Prosit 2020 was not trained on. In these data that means N-terminal acetylation, answered with HTTP 400.

Per dataset, model, metric and incorrect-sequence type, the results are:

- **ROC AUC**: the probability that the correct sequence outscores the incorrect one (Mann–Whitney; ties count half).
  The **95% CI** is a percentile bootstrap with 1,000 resamples of spectra; each resample keeps a spectrum's correct
  and incorrect scores together.
- **Score distributions**: the figure shows those of the spectral angle; `scores.csv` holds every score.
- **Spectral angle at 0.6, 0.7, 0.8 and 0.9**: the true-positive rate (correct PSMs at or above the threshold) and the
  false-positive rate (incorrect PSMs at or above it).
- **The Figure 2 PSM** (HeLa scan 11648, `EFHLNESGDPSSK`, charge 2) under both models.

## Run it

From the repository root:

```bash
uv run python analyses/204_target_decoy/target_decoy.py --out ~/pmcp/analyses/204
```

It needs:

- network access to Zenodo, PRIDE (about 600 spectra plus the *S. brodae* RAW file) and Koina;
- ThermoRawFileParser, as in [#207](../207_random_matches/README.md#run-it).

Options:

- `--cache-dir` keeps the downloads and the Koina predictions (default `OUT/cache`). Point it at #207's cache to reuse
  that analysis's spectra.
- `--spectra OUT/spectra.jsonl` scores the spectra of an earlier run again.
- `--models ms2pip,prosit` chooses the models;
- `--bootstrap` and `--workers` set the bootstrap resamples and the parallel Koina requests.

Everything is written to `--out`, which must be outside the repository:

- `figure_204_target_decoy.pdf` / `.png`;
- `auc.csv`, `sa_thresholds.csv`, `scores.csv`, `coverage.csv`;
- `results.md`;
- `spectra.jsonl`;
- `provenance.json`.

`tests/test_analysis_204_target_decoy.py` runs the script in CI on two published spectra with the offline `mock`
predictor.
