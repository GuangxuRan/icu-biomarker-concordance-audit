# Replication of laboratory–mortality associations across ICU databases

Code and aggregate results for the article *"Replication of laboratory–mortality associations across ICU databases: a severity-stratified permutation analysis in stroke and sepsis"*.

The repository contains the extraction SQL, the analysis code and the aggregate
outputs needed to reproduce every estimate, table and figure in the article.
Patient-level data are not included: MIMIC-IV, eICU-CRD and MIMIC-IV-Note are
available only to credentialed users under the PhysioNet data use agreement,
and every script runs on a local copy of those databases.

## Repository structure

```
sql/          Extraction queries for MIMIC-IV and eICU-CRD (PostgreSQL)
analysis/     Analysis scripts (Python)
results/      Aggregate outputs reported in the article (no patient-level rows)
  primary/    Stroke cohort, primary definition
  hrr/        Stroke cohort restricted to patients with hemoglobin and RDW
  sepsis/     Sepsis cohorts
  null/       Severity-stratified permutation references and effect-size agreement
  simulation/ Shared-severity simulation (synthetic data)
  extras/     COPD row of Table 1 and eICU-CRD unit types
literature/   PubMed records of published ratio studies
```

## Data sources

| Database | Version | DOI |
|---|---|---|
| MIMIC-IV | 3.1 | https://doi.org/10.13026/kpb9-mt58 |
| eICU Collaborative Research Database | 2.0 | https://doi.org/10.13026/C2WM1R |
| MIMIC-IV-Note | 2.2 (phenotype check only) | https://doi.org/10.13026/1n74-ne17 |

Access requires PhysioNet credentialing and a signed data use agreement. The SQL
assumes PostgreSQL builds of both databases and the `mimiciv_derived` concepts
from the mimic-code repository (https://github.com/MIT-LCP/mimic-code): SAPS-II,
OASIS, APS III, first-day GCS and SOFA, ventilation, vasopressors and Sepsis-3.

## Requirements

Python 3.10 or later. The analysis was run with Python 3.13, pandas 3.0.5,
numpy 2.5.3, scipy 1.18.1, statsmodels 0.15.0, scikit-learn 1.9.1 and
matplotlib 3.11.2:

```bash
pip install -r requirements.txt
```

## Reproducing the analysis

### 1. Extract the data

Run each query in the database it names and save the result as CSV under the
name shown. Put all ten files in one folder, for example `data/` (excluded from
version control by `.gitignore`).

| Query | Output file |
|---|---|
| `sql/01_stroke_cohort_MIMIC-IV.sql` | `stroke_mimic_base.csv` |
| `sql/01_stroke_cohort_eICU-CRD.sql` | `stroke_eicu_base.csv` |
| `sql/02_units_severity_MIMIC-IV.sql` | `stroke_mimic_units_scores.csv` |
| `sql/02_units_severity_eICU-CRD.sql` | `stroke_eicu_units_apache.csv` |
| `sql/03_laboratory_panel_MIMIC-IV.sql` | `stroke_mimic_labs.csv` |
| `sql/03_laboratory_panel_eICU-CRD.sql` | `stroke_eicu_labs.csv` |
| `sql/04_labfree_severity_MIMIC-IV.sql` | `stroke_mimic_oasis.csv` |
| `sql/04_labfree_severity_eICU-CRD.sql` | `stroke_eicu_labfree.csv` |
| `sql/05_sepsis_cohort_MIMIC-IV.sql` | `sepsis_mimic.csv` |
| `sql/05_sepsis_cohort_eICU-CRD.sql` | `sepsis_eicu.csv` |

Definitions fixed in the SQL (details in Additional file 1 of the article):

- **Stroke**: ICD-9 or ICD-10 code for ischemic stroke, intracerebral,
  subarachnoid, other or unspecified hemorrhage; first ICU stay; age 18 years
  or older; ICU admission within 48 h of hospital admission; in-hospital
  outcome known.
- **Sepsis**: MIMIC-IV Sepsis-3 with suspected infection no later than 24 h
  after ICU admission; eICU-CRD APACHE admission diagnosis beginning "Sepsis".
  Stroke codes excluded in both databases.
- **Laboratory values**: the value closest to ICU admission within ±6 h.
- **ICU-level units (MIMIC-IV)**: first care unit not an intermediate,
  step-down, neurology step-down or post-anesthesia care unit.
- **Laboratory-free severity**: OASIS (MIMIC-IV derived table; rebuilt for
  eICU-CRD from non-laboratory APACHE inputs in `analysis/labfree.py`).

### 2. Run the analysis

From the repository root:

```bash
python analysis/run_all.py --data data --out results_local
```

This runs the scripts in the order below and writes one log per step to
`results_local/logs/`. Total run time is about 30–60 minutes on a laptop.

| Step | Script | Output |
|---|---|---|
| 1 | `01_stroke_audit.py --cohort all` | Cohort flow, Table 1, laboratory coverage, eight-marker adjustment ladder (Table 2), ratio decomposition, recorded-value analysis, hospital coding interaction, ΔAUROC, attenuation shares, 105-measure background in stroke |
| 2 | `01_stroke_audit.py --cohort hrr` | The same outputs in the hemoglobin- and RDW-gated cohort |
| 3 | `03_paper_reproduction.py` | Approximate reconstruction of three published studies along the adjustment ladder (Table 3) |
| 4 | `02_sepsis_background.py` | Sepsis cohorts and coverage, 105-measure background in sepsis, Hb/RDW-gated sensitivity, subsamples matched to stroke in size and deaths (B = 100) |
| 5 | `04_background_bootstrap.py` | Cluster bootstrap of background concordance: patients in MIMIC-IV, hospitals in eICU-CRD (B = 200) |
| 6 | `05_figures.py` | Figures 1–5 and the graphical abstract as PDF, EPS and 1000-dpi TIFF |

`common.py` holds cohort loading, marker construction, pooled standardisation
and the weighted logistic engine with robust (HC0) or hospital-clustered
standard errors.

Random seeds: cross-fitting 20261207; matched sepsis subsamples 20261208;
bootstrap 20261209.

### 3. Permutation references, agreement, simulation and figures

These scripts are run separately, after step 2. `N` is an output folder.

```bash
# primary reference: unit level x full-score decile
python analysis/06_null_permutation.py --data data --out N --B 1000 --strata 10 --by full
# laboratory-free OASIS deciles
python analysis/06_null_permutation.py --data data --out N --B 500 --strata 10 --by oasis
# sensitivity: 20 strata; hospital x severity tertile in eICU-CRD; no severity strata
python analysis/06_null_permutation.py --data data --out N --B 200 --strata 20 --by full
python analysis/06_null_permutation.py --data data --out N --B 200 --by full_hosp
python analysis/06_null_permutation.py --data data --out N --B 50 --by none
```

Add `--population sepsis` for the sepsis cohorts (20 permutations were used with `--by none`).

| Script | Output |
|---|---|
| `06_null_permutation.py` | `results/null/null_*`: replication under each reference (Table 2, Fig. 2; Tables S7, S9–S11) |
| `07_estimation_agreement.py` | Agreement in effect size (Table S12) |
| `08_simulation.py --reps 50` | `results/simulation/` (Table S13) |
| `09_table1_extras.py` | `results/extras/` (Table 1, Table S4) |
| `10_figures.py` | Figures 1–3 of the article, drawn from `results/` only (`FIG_OUT` sets the output folder) |

`03_paper_reproduction.py`, `05_figures.py` and the hospital coding outputs belong to an
earlier version of the analysis and are not reported in the article.

### 4. Check the results

```bash
python analysis/compare_results.py --ref results --new results_local
```

This compares every aggregate output of the rerun with the files in
`results/` and prints the headline numbers of the abstract side by side.

## Literature records

`literature/ratio_title_records_78.csv` lists the 78 PubMed records retrieved
in the literature search, with bibliographic details, the screening decision (71 stroke
ratio studies) and keyword coding of titles and abstracts.
`literature/README_literature.md` describes each column.

## Citation

If you use this code, please cite the article and this repository; citation
details are in `CITATION.cff`.

## License

Code is released under the MIT License (see `LICENSE`). The source databases
remain subject to their PhysioNet licences.
