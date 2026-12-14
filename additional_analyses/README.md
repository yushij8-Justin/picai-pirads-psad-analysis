# Additional analyses and revised figures

The sampling comparisons and PI-RADS sensitivity analyses were added after the primary results were known. The [frozen plan](../02_design/sap.md), [primary analysis](../04_analysis/run.py) and [primary estimates](../04_analysis/results/primary_auc.csv) remain unchanged. This directory uses the original files from commit `50797fe1fab3e3b85372c8b27a6886b51f108bbc`.

## Reproduce

Run the following commands from the repository root using the Python 3.12 environment and pinned dependencies in the [main README](../README.md). Keep Python assertions enabled. Fetch the verified source once if `03_data/raw/marksheet.csv` is absent.

```bash
.venv/bin/python 03_data/fetch_data.py
```

The next commands regenerate the seven aggregate CSV files in `additional_analyses/results` and render two PDFs in `05_figures`. Run in a fresh checkout to preserve your own local outputs. The figure and AUC scale scripts use only existing aggregates.

```bash
.venv/bin/python additional_analyses/selection_description.py
.venv/bin/python additional_analyses/check_selection.py
.venv/bin/python additional_analyses/auc_scale.py
.venv/bin/python additional_analyses/pirads_encoding.py
.venv/bin/python additional_analyses/check_pirads_encoding.py
.venv/bin/python additional_analyses/make_figures.py --paper . --out 05_figures
shasum -a 256 -c additional_analyses/SHA256SUMS
```

The checksum list covers this directory's scripts, documentation and reference CSVs. Use `sha256sum -c` in place of `shasum -a 256 -c` on Linux. Exact file hashes can depend on numerical libraries and line endings. The checks also compare primary AUC estimates and intervals numerically, inspect training counts and tabulate failed fits.

## Interpreting the outputs

- **Sampling records.** `selection_baseline.csv`, `selection_coverage.csv` and `selection_overlap.csv` describe all 1,500 MRI examinations and identify repeat examinations. The patient-level comparison uses the earliest examination for each of 1,476 patients, breaking date ties by study ID. Separate summaries compare the presence and absence of a tissue-sampling record. Coverage in this public dataset cannot establish a center's clinical biopsy rate. No disease labels are used for this comparison.
- **AUC scale.** `auc_scale.csv` expresses the equally weighted mean paired AUC difference of 0.0316 as a 3.16 percentage point increase in the probability of correctly ranking a case and a noncase within a center, with half credit for ties. The interval uses the original joint bootstrap. This measure does not estimate biopsies avoided or net clinical benefit.
- **PI-RADS coding.** `pirads_encoding_auc.csv` reports paired estimates with the same 982 patients, three held-out centers and 2,000 refits stratified by center and outcome (seed `20261211`). The original numeric model is compared with unpenalized five-category fits, five categories with adjacent-level smoothing and an unpenalized model combining levels 1 and 2. Smoothing adds half the sum of squared adjacent differences in category intercepts to the summed negative log likelihood. The calculated PSA density term is unpenalized.
- **Sparse categories.** With PCNN held out, the single training observation at PI-RADS 1 was a noncase. The unpenalized five-category model had no finite three-center estimate. Blank fields indicate unavailable or unreported quantities. Intervals require a complete point estimate and at least 95% complete draws. The smoothed and combined-level analyses retained 2,000 and 1,922 draws, respectively. `pirads_encoding_support.csv` and `pirads_encoding_diagnostics.csv` give training counts and reasons for failure. Failures can overlap across folds.

## Figure generation and software records

`make_figures.py` uses Matplotlib 3.11.2 to draw the cohort flowchart and the paired AUC difference plot from `03_data/flow.json` and `04_analysis/results/primary_auc.csv`. The original plotting script is preserved separately. The figure script prints SHA-256 hashes of the two input files and the two PDFs. Rendered bytes may vary across environments.

OpenAI Codex assisted with the original analysis scripts (CLI 0.176.0-alpha.10), additional analyses and checks, and revised plotting code (CLI 0.177.1). These CLI versions identify the recorded development tools for the original scripts and revised figures only. Reproduction requires no AI service. Only aggregate results are distributed. See the [source data and terms](../README.md#data-and-terms).
