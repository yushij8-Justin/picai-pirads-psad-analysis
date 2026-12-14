# PI-CAI routine PI-RADS plus calculated PSA density

Reproducible code and aggregate outputs for a retrospective comparison of routine PI-RADS alone with PI-RADS plus calculated PSA density (`PSA / prostate volume`) in the public PI-CAI training and development cohort. The analysis concerns patients with recorded tissue sampling and uses leave-one-center-out validation across PCNN, RUMC, and ZGT. The frozen outcome is ISUP grade group ≥2.

This repository accompanies a manuscript in preparation. The numerical results here describe the selected histopathology-verified public sample; they do not establish biopsy avoidance safety or performance in an independent external cohort.

## Contents

- `02_design/sap.md`: author-approved statistical analysis plan, frozen before disease-outcome analysis (SHA-256 `5260b9d084090502717ffc2baf8b65d17efe838da964670b5803281ead902998`).
- `03_data/fetch_data.py`: downloads the exact public clinical marksheet by Git blob SHA and verifies its SHA-256. The row-level marksheet is excluded from this repository.
- `04_analysis/run.py`: patient selection, label audit, primary and sensitivity analyses, and aggregate outputs. The primary analysis uses 2,000 stratified patient bootstrap refits with seed `20261211`.
- `04_analysis/prepare_reporting.py`, `summarize_cohort.py`, `check_outputs.py`: aggregate reporting and consistency checks.
- `04_analysis/results/`: aggregate results from the frozen run; no patient rows, IDs or individual predictions.
- `05_figures/make_figures.py`: recreates cohort-flow and AUC-difference figures from aggregate results.
- [Additional analyses and revised figures](additional_analyses/README.md) provides the post hoc sampling comparisons and PI-RADS sensitivity analyses, an interpretation of the AUC difference, and code to redraw both figures. These analyses supplement the original plan. The frozen plan and original analysis remain unchanged.

## Reproduce

For the supplementary analyses and revised plots, follow the [reproduction instructions](additional_analyses/README.md) after setting up the original data and environment below.

Use Python 3.12. The package versions used in the analysis are pinned in `requirements.txt`.

```bash
python3 -m venv .venv
.venv/bin/python -m pip install -r requirements.txt
.venv/bin/python 03_data/fetch_data.py
.venv/bin/python 04_analysis/run.py --self-test
.venv/bin/python 04_analysis/run.py
.venv/bin/python 04_analysis/check_outputs.py
.venv/bin/python 05_figures/make_figures.py
```

Run these commands from the repository root. `run.py` checks the source and frozen plan hashes before reading outcomes. It writes only aggregate tables, JSON summaries and figures. The included `results/` files can be compared with regenerated output.

## Data and terms

The source marksheet is maintained by the [PI-CAI annotation repository](https://github.com/DIAGNijmegen/picai_labels/blob/main/clinical_information/marksheet.csv). The precise source Git blob SHA is `8c0e1ab6693edcc721375209d759032d0d5c6cce`; its SHA-256 is `23eab23790886258440b4af2842733332003f2c59f0a007b1e7b6b44572cf0ae`. The [PI-CAI data page](https://pi-cai.grand-challenge.org/DATA/) states that the dataset is anonymized and provided under CC BY-NC 4.0. Data reuse must follow those source terms. The public data are not copied into this code repository.

The analysis code is publicly viewable here. No separate reuse license has been assigned to this code release.
