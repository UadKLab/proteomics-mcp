# The same spectra identified by two engines (#206)

## Question

When a database search and a de novo engine identify the same spectra, where do they agree, where do they differ, and
which of the two peptides does the spectrum support when they differ? The metrics of proteomics-mcp are computed for
both candidates on the same spectrum, so the comparison does not depend on either engine's own score.

Agreement with a search engine is not ground truth. Two engines can agree on a wrong peptide, and where they differ,
the spectrum's support for one peptide over the other is evidence, not proof.

## Data

- **Run.** *Candidatus* Scalindua brodae, PXD044934, run `20230608_EV_EVO_KK_FAIMS_2CV_Endurance_30SPD_1475_Sbrodae`
  (Orbitrap, HCD, FAIMS).
- **Identifications.** The two deposited tables of the Zenodo supplement (record 23295902):
  - Proteome Discoverer (Sequest HT, Percolator): `processed/sbrodae/proteome_discoverer_PSMs.xlsx`, 9,068 PSMs, one
    per scan, all at PD's "High" confidence.
  - Casanovo: `processed/sbrodae/casanovo_predictions.csv`, 9,053 predictions, with no scan numbers.
- **Spectra.** PRIDE serves MS1 spectra for this run's scan numbers (#211), so the script downloads the RAW file
  (265 MB) and converts it with ThermoRawFileParser, as in `analyses/207_random_matches`. The converted spectra are
  checked peak for peak against the published ones in `examples/19_proteome_discoverer_top5`.

## Limitation: Casanovo's coverage

The deposited Casanovo results cover only the spectra PD identified: every prediction has the precursor of a PD PSM,
and each carries PD's peptide as its label (`targets`). The run therefore cannot show spectra identified by Casanovo
alone. The "Casanovo only" count is reported as measured (0), and it says nothing about what Casanovo would find on the
spectra PD did not identify. That question needs Casanovo run on every MS2 spectrum of the RAW file.

## Method

1. **Join.** A Casanovo prediction is placed on the scan of the PD PSM with the same precursor (m/z as written, to 5
   decimals, and charge) whose sequence is the prediction's label.
   - Where PD reports the protein N-terminal Met as removed (`N-Term(Prot)(Met-loss)`), a label that keeps the Met
     also matches.
   - The join never looks at Casanovo's peptide, so it cannot favour agreement.
   - Predictions whose precursor and label match several PD PSMs are not placed. They are listed in `unplaced.csv`,
     and their PD scans count as "PD only: scan unresolved".
2. **Overlap.** Every MS2 scan of the run falls into one group:
   - both engines;
   - PD only: no prediction, an empty prediction, or a prediction that could not be placed;
   - Casanovo only;
   - neither.
3. **Agreement** on the shared scans, with I and L equal and modifications compared in UNIMOD form (as the adapters
   write them). There are three outcomes:
   - same peptide;
   - same residues with other modifications;
   - a different sequence.
4. **Scoring.** On every shared scan both peptides are scored against the spectrum, or one peptide where they agree.
   - Models: MS2PIP HCD and Koina Prosit 2020 HCD, with the 0.2.0 annotation settings.
   - Metrics: spectral angle, matched-ion fraction, explained intensity, XCorr and hyperscore. XCorr and hyperscore
     need no prediction.
   - The Koina collision energy is the spectrum's NCE, from its scan filter.
   - A Koina request that fails (timeout, DNS, HTTP 5xx) is tried up to six times, with waits of 5, 10, 20, 40 and
     60 s; an HTTP 4xx refusal is not retried. What still fails is recorded, and `coverage.csv` groups the reasons
     (for example, every "Koina not reachable" together, and the modifications Prosit does not take with a count
     each).
   - Prosit's limits are checked before asking Koina, and a peptide outside them is recorded with the reason:
     - at most 30 residues and charge 6;
     - only Met oxidation and Cys carbamidomethylation, so Casanovo's deamidation, carbamylation and N-terminal
       modifications are not scored by Prosit.
5. **Disagreements.** For each metric and model, the script counts how often the spectrum supports PD's or Casanovo's
   peptide better.
   - It checks whether each peptide fits the precursor mass (within 20 ppm after the package's isotope correction),
     and splits the disagreements by whether Casanovo's peptide fits. A peptide that does not fit is a different
     molecule from the one isolated, however well its fragments match.
   - Agreement and the Casanovo-better share are reported by Casanovo's sequence probability and by PD's Percolator
     PEP.
   - The disagreements at Casanovo probability ≥ 0.9 are listed one by one (`candidates.csv`). They are candidates for
     a closer look, not conclusions: a better spectral angle for Casanovo's peptide does not make it correct, and PD's
     peptide passed Percolator at q ≤ 0.01.
6. **Figure.**
   - (A) The overlap.
   - (B) Spectral-angle distributions per model:
     - the agreed peptides;
     - PD's peptides where the engines differ;
     - Casanovo's peptides where the engines differ.
   - (C) Mirror plots with Prosit, one agreement and one disagreement (both candidates on the same scan). The examples
     are chosen by rule; `--examples AGREE,DISAGREE` overrides it.
     - Agreement: the one whose spectral angle is nearest the agreements' median, among peptides of 8–16 residues.
     - Disagreement: among sequence disagreements where both peptides have 8–16 residues and fit the precursor, the
       one whose spectral-angle difference is nearest the median.

## Rerun

One command, from the repository root:

```sh
uv run python analyses/206_cross_engine/cross_engine.py --out ~/pmcp/analyses/206 --thermo-raw-parser PATH
```

It needs:

- network access to Zenodo (24 MB), the PRIDE FTP (the 265 MB RAW file) and Koina;
- ThermoRawFileParser, given as in `analyses/207_random_matches/README.md`. On an Apple-silicon Mac, use the two-line
  Docker wrapper described there.

Options:

| Option | Effect |
|---|---|
| `--cache-dir` | keeps the downloads and the Koina predictions (default `OUT/cache`) |
| `--zenodo-zip` | uses a local copy of the supplement |
| `--spectra OUT/spectra.jsonl.gz` | scores the spectra of an earlier run, with no RAW file and no ThermoRawFileParser |
| `--models` | `ms2pip,prosit` by default; `mock` runs offline (used in the CI test) |
| `--pd-table`, `--casanovo-table` | other exports of the two engines for the same run |

Everything is written to `--out`, which must be outside the repository:

| File | Contents |
|---|---|
| `figure_206_cross_engine.pdf` / `.png` | the figure |
| `results.md` | the numbers, in prose and tables |
| `joined.csv` | one row per PD PSM: the linked prediction, both peptides, the engines' scores and the category |
| `unplaced.csv` | predictions without a scan |
| `overlap.csv` | the overlap counts |
| `scores.csv` | every candidate, model and metric |
| `metric_summary.csv` | median and quartiles of each metric per group |
| `disagreements.csv` | which candidate the spectrum supports, per metric, model, kind of disagreement and whether Casanovo's peptide fits the precursor |
| `candidates.csv` | the disagreements at Casanovo probability ≥ 0.9, one row each |
| `by_confidence.csv` | the same by the engines' own scores |
| `coverage.csv` | what each model could not score, and why |
| `spectra.jsonl.gz` | the spectra of the shared scans |
| `provenance.json` | versions, commit, settings and the examples |

`tests/test_analysis_206_cross_engine.py` runs the script on five published PD PSMs, with a hand-made Casanovo table
(one case of each kind) and the mock predictor.
