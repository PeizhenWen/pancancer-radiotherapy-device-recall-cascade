# Prior 510(k) Predicate Recalls, Dual Visibility Clocks, and Software Failures in Radiotherapy Devices: A 50-Year Lifecycle Analysis

Reproducible Python (3.10) and R (4.5.3) regulatory lifecycle analytics pipeline, live openFDA `136/139` exact-date external predicate backfill (`0` January-1 proxy dates; `1,519/1,519` exact chronological predicate edges), official 3-cause competing-risks Aalen-Johansen CIF and Fine-Gray modeling across dual FDA visibility clocks (Clock 1 initiation vs Clock 2A/2B FDA visibility) with `611` within-manufacturer platform-lineage clustering, `57/57` Python-vs-R 4.5.3 (`digits = NA`) dual-engine parity verification, MAUDE computational adjudication, tri-national cross-border triangulation (US FDA, UK MHRA, Health Canada), vector figure generation, and frozen aggregate outputs.

> **Versioning note:** The immutable `v1.0-submitted` tag preserves the initial submission snapshot, while the `main` branch provides the updated reproducible analysis pipeline, R 4.5.3 dual-engine verification (`digits = NA`), and frozen aggregate results.

## Contents

### `code/`
- `code/stage1a_pull_all_public_data.py`
- `code/stage1b_maude_adjudication.py`
- `code/stage1c_backfill_and_cohort.py`
- `code/stage1c_r_survival.R`
- `code/stage1c_survival_predicate_models.py`
- `code/stage1d_cross_border.py`
- `code/stage1d_cross_border_triangulation.py`
- `code/stage1e_parity_and_ledger.py`
- `code/stage2_generate_figures.py`

### `results/`
- `results/adjudication_379_cases.csv`
- `results/backfill_139_proxy_audit.csv`
- `results/k510_pdf_features.csv`
- `results/maude_adjudication_results.json`
- `results/maude_classified.csv`
- `results/predicate_edges.csv`
- `results/predicate_edges_verified.csv`
- `results/predicate_extraction_audit_100.csv`
- `results/stage1c_descriptive_and_dag.json`
- `results/stage1c_python_summary.json`
- `results/stage1c_r_results.json`
- `results/stage1d_cross_border_results.json`
- `results/stats_ledger.json`
- `results/survival_cohort_ge2003.csv`
- `results/survival_recurrent_ag.csv`
- `results/survival_tvc_init.csv`
- `results/survival_tvc_vis.csv`
- `results/tri_national_matched_pairs.csv`

### `environment/`
- `environment/MANIFEST.sha256`
- `environment/r_packages.txt`
- `environment/requirements.txt`

## Reproduction

1. Install Python 3.10 dependencies (`pip install -r environment/requirements.txt`) and R 4.5.3 packages (`cmprsk`, `survival`, `coxphf`, `jsonlite`) listed in `environment/r_packages.txt`.
2. Retrieve public openFDA 510(k), FDA Recall, FDA MAUDE, UK MHRA, and Health Canada datasets via `code/stage1a_pull_all_public_data.py`.
3. Run `code/stage1b_maude_adjudication.py`, `code/stage1c_survival_predicate_models.py`, and `code/stage1c_backfill_and_cohort.py` to execute live openFDA exact-date predicate backfill (`136/139`) and build the `611`-lineage dual-clock survival cohorts.
4. Run `code/stage1d_cross_border.py` for tri-national cross-border triangulation and `Rscript code/stage1c_r_survival.R` (`digits = NA`) for official 3-cause Aalen-Johansen CIF, Fine-Gray sHR, and lineage-clustered Cox models.
5. Run `code/stage1e_parity_and_ledger.py` to verify `57/57` Python-vs-R parity checks in `results/stats_ledger.json`, then run `code/stage2_generate_figures.py` to reproduce vector figures.

Verify file integrity of all analytical scripts and frozen aggregate results via:

```bash
shasum -a 256 -c environment/MANIFEST.sha256
```

## Data Availability & Ethics

All inputs derive exclusively from publicly available, de-identified regulatory, clinical trial registry, pharmacovigilance, and published benchmark datasets. No individual-level private health information is stored in this repository.

## License

Released under the MIT License (see `LICENSE`).
