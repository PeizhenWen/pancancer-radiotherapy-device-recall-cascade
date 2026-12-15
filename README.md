# Prior 510(k) Predicate Recalls, Software Failures, and International Postmarket Safety of Radiotherapy Devices: A 50-Year Regulatory Lifecycle Analysis

Analysis scripts, figure-generation code, and aggregate summary outputs supporting the study above. All inputs derive exclusively from publicly available, de-identified datasets.

## Contents

### `code/`
- `code/stage1a_pull_all_public_data.py`
- `code/stage1b_maude_adjudication.py`
- `code/stage1c_fine_gray.R`
- `code/stage1c_survival_predicate_models.py`
- `code/stage1d_cross_border_triangulation.py`
- `code/stage2_generate_figures.py`
- `code/tnr_nogrid_mpl.py`

### `results/`
- `results/adjudication_379_cases.csv`
- `results/k510_pdf_features.csv`
- `results/master_results.json`
- `results/maude_adjudication_results.json`
- `results/predicate_edges.csv`
- `results/predicate_edges_verified.csv`
- `results/predicate_extraction_audit_100.csv`
- `results/stage1c_descriptive_and_dag.json`
- `results/stage1c_survival_r_results.json`
- `results/stage1d_cross_border_results.json`
- `results/survival_cohort_ge2003.csv`
- `results/survival_recurrent_ag.csv`
- `results/survival_tvc_cox.csv`
- `results/tri_national_matched_pairs.csv`

### `environment/`
- `environment/raw_data_sha256.json`
- `environment/python_requirements.lock`
- `environment/r_session_info.txt`

## Reproduction

1. Install the Python and/or R dependencies listed in `environment/`.
2. Retrieve the public source datasets using the acquisition scripts in `code/`.
3. Execute the analytical and statistical scripts in `code/` to regenerate `results/master_results.json` and derived summary tables.
4. Run the figure-generation script(s) in `code/` to reproduce the publication figures in `figures/`.
