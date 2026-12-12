# Code for "Cross-database concordance of laboratory biomarker associations in intensive care: an empirical audit in stroke and sepsis"

This folder holds what is needed to rebuild the analysis data from the source
databases and to reproduce every estimate, table and figure in the paper.
Patient-level data cannot be shared under the PhysioNet credentialed-access
licence; every script runs on a local copy of the databases.

## Data sources

| Database | Version | Access |
|---|---|---|
| MIMIC-IV | v3.1 (https://doi.org/10.13026/kpb9-mt58) | PhysioNet credentialed access |
| eICU Collaborative Research Database | v2.0 (https://doi.org/10.13026/C2WM1R) | PhysioNet credentialed access |
| MIMIC-IV-Note | v2.2 (https://doi.org/10.13026/1n74-ne17) | PhysioNet credentialed access; phenotype check only |

The SQL was written for PostgreSQL with the official build scripts and the
`mimiciv_derived` concepts from mimic-code (SAPS-II, OASIS, first-day GCS,
ventilation, vasopressors, Sepsis-3). mimic-code commit: [AUTHORS: insert].

## 1. Extraction (`sql/`)

Run each script in the database it names and save the result as CSV under the
file name on the right; the analysis scripts read them from one folder.

| Script | Output CSV |
|---|---|
| `01_stroke_cohort_MIMIC-IV.sql` | `stroke_mimic_base.csv` |
| `01_stroke_cohort_eICU-CRD.sql` | `stroke_eicu_base.csv` |
| `02_units_severity_MIMIC-IV.sql` | `stroke_mimic_units_scores.csv` |
| `02_units_severity_eICU-CRD.sql` | `stroke_eicu_units_apache.csv` |
| `03_laboratory_panel_MIMIC-IV.sql` | `stroke_mimic_labs.csv` |
| `03_laboratory_panel_eICU-CRD.sql` | `stroke_eicu_labs.csv` |
| `04_labfree_severity_MIMIC-IV.sql` | `stroke_mimic_oasis.csv` |
| `04_labfree_severity_eICU-CRD.sql` | `stroke_eicu_labfree.csv` |
| `05_sepsis_cohort_MIMIC-IV.sql` | `sepsis_mimic.csv` |
| `05_sepsis_cohort_eICU-CRD.sql` | `sepsis_eicu.csv` |

Definitions fixed in the SQL (details in Appendix A.2–A.5 of the paper):

* Stroke: ICD-9/ICD-10 stroke code (ischemic, intracerebral, subarachnoid, other
  or unspecified hemorrhage), first ICU stay, age 18 years or more, ICU admission
  within 48 h of hospital admission, in-hospital outcome known.
* Sepsis: MIMIC-IV Sepsis-3 with suspected infection no later than 24 h after ICU
  admission; eICU-CRD APACHE admission diagnosis beginning "Sepsis". Stroke codes
  excluded in both.
* Laboratory values: the value closest to ICU admission within ±6 h.
* ICU-level units (MIMIC-IV): first care unit not an intermediate, step-down,
  neurology step-down or PACU unit.
* Laboratory-free severity: OASIS (MIMIC-IV derived; eICU-CRD rebuilt from the
  non-laboratory APACHE inputs, see `labfree.py`).

## 2. Analysis (`analysis/`)

Tested with Python 3.13.18, pandas 3.0.5, numpy 2.5.3, scipy 1.18.1,
statsmodels 0.15.0, scikit-learn 1.9.1 and matplotlib 3.11.2.

Put the ten input CSVs, under the names in section 1, in one folder (for
example `data/`, which `.gitignore` keeps out of version control). Then either
run everything with one command:

```bash
pip install -r requirements.txt
python analysis/run_all.py --data data --out results_local
python analysis/compare_results.py --ref results --new results_local
```

or run the steps one by one, in this order (each writes CSV files to `--out`):

```bash
python 01_stroke_audit.py        --data <csv> --out results/primary --cohort all
python 01_stroke_audit.py        --data <csv> --out results/hrr     --cohort hrr
python 03_paper_reproduction.py  --data <csv> --out results/primary
python 02_sepsis_background.py   --data <csv> --out results/sepsis \
       --stroke_bg results/primary/background_stroke_105.csv
python 04_background_bootstrap.py --data <csv> --out results/primary
python 05_figures.py             --res results --out figures
```

`compare_results.py` checks every aggregate CSV of a rerun against `results/`
and prints the headline numbers of the abstract side by side.

| Script | What it produces |
|---|---|
| `common.py` | Cohort loading, marker construction, pooled standardisation, weighted logistic engine with HC0 or cluster-robust SEs |
| `labfree.py` | eICU-CRD OASIS rebuilt from non-laboratory inputs; cross-fitted laboratory-free spline score |
| `01_stroke_audit.py` | Cohort flow, Table 1, laboratory coverage, eight-marker adjustment ladder (Table 2), ratio decomposition, recorded-value analysis, hospital coding interaction, ΔAUROC, attenuation shares, 105-measure background in stroke |
| `02_sepsis_background.py` | Sepsis cohorts, coverage, 105-measure background in sepsis, Hb/RDW-gated sensitivity, subsamples matched to stroke in size and deaths (B = 100) |
| `03_paper_reproduction.py` | Approximate reconstruction of three published studies and their audit along the ladder (Table 3) |
| `04_background_bootstrap.py` | Cluster bootstrap of background concordance (patients in MIMIC-IV, hospitals in eICU-CRD; B = 200) |
| `05_figures.py` | Figures 1–5 and the graphical abstract as PDF, EPS and 1000-dpi TIFF |
| `run_all.py` | Runs 01 (both cohorts), 03, 02, 04 and 05 in order, one log per step |
| `compare_results.py` | Compares a rerun with the reported aggregate results |

Seeds: cross-fitting 20261207; matched sepsis subsamples 20261208; bootstrap 20261209.
Standard errors: HC0 robust in MIMIC-IV; clustered by hospital in eICU-CRD.

## 3. Aggregate results (`results/`)

The CSV files under `results/` are the aggregate outputs of the runs reported in
the paper (no patient-level rows). `literature/ratio_title_records_78.csv` lists
the 78 PubMed records behind Table A.1 with PMID, DOI, year and ratio family.
