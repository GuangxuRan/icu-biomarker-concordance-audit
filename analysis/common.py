"""Shared data loading, cohort definitions and model helpers.

Input files (CSV exports of the SQL scripts in ../sql), placed in one folder:
  stroke_mimic_base.csv        01_stroke_cohort_MIMIC-IV.sql
  stroke_eicu_base.csv         01_stroke_cohort_eICU-CRD.sql
  stroke_mimic_units_scores.csv 02_units_severity_MIMIC-IV.sql
  stroke_eicu_units_apache.csv  02_units_severity_eICU-CRD.sql
  stroke_mimic_labs.csv        03_laboratory_panel_MIMIC-IV.sql
  stroke_eicu_labs.csv         03_laboratory_panel_eICU-CRD.sql
  stroke_mimic_oasis.csv       04_labfree_severity_MIMIC-IV.sql
  stroke_eicu_labfree.csv      04_labfree_severity_eICU-CRD.sql
  sepsis_mimic.csv             05_sepsis_cohort_MIMIC-IV.sql
  sepsis_eicu.csv              05_sepsis_cohort_eICU-CRD.sql
"""
import os, re, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import pandas as pd
import statsmodels.formula.api as smf
import labfree as LF

COVL = ["age", "male_sex", "white_race", "race_unknown", "hypertension", "diabetes", "atrial_fibrillation",
        "heart_failure", "ckd", "copd", "malignancy"]
NONLAB = ["gcs_total", "mechanical_ventilation_flag", "vasopressor_flag"]
BASE = "y ~ z + " + " + ".join(COVL)
NONLAB_F = BASE + " + " + " + ".join(NONLAB)
MARKERS = ["HRR", "RAR", "LAR", "RPR", "GLR", "AnionGap", "Glucose", "BAR"]
A14 = ["wbc_6h", "platelet_6h", "hgb_6h", "rdw_6h", "glucose_6h", "bun_6h", "creatinine_6h", "sodium_6h",
       "potassium_6h", "chloride_6h", "bicarbonate_6h", "anion_gap_6h", "calcium_6h", "inr_6h"]
LF_MIMIC = ["age", "o_preiculos", "o_gcs", "o_heartrate", "o_meanbp", "o_resprate", "o_temp", "o_urineoutput",
            "o_mechvent", "o_electivesurgery"]
LF_EICU = ["age", "preicu_los_minutes", "aps_gcs_total", "aps_heart_rate", "aps_mean_bp", "aps_resp_rate",
           "aps_temperature_c", "aps_urine_ml_24h", "aps_dialysis", "aps_gcs_unable_meds", "vent_any"]


def _read(d, name):
    return pd.read_csv(os.path.join(d, name), low_memory=False)


def _phenotype(d):
    return pd.Series(np.where(d.ich_flag == 1, "ICH", np.where(d.sah_flag == 1, "SAH",
                     np.where(d.other_nich_flag == 1, "OTHER", "IS"))), index=d.index)


def load_stroke(data, cohort="all"):
    """Stroke cohorts.

    cohort="all" (primary): stroke phenotype, adult, index ICU stay beginning within 48 h of hospital
    admission, in-hospital outcome known. Each model then uses the patients with the values it needs.
    cohort="hrr" (sensitivity): additionally requires a hemoglobin/RDW pair within +/-6 h of ICU
    admission (the original HRR-study gate, primary_c5_48h_admission_eligible_flag)."""
    m0, e0 = _read(data, "stroke_mimic_base.csv"), _read(data, "stroke_eicu_base.csv")
    ms1, es1 = _read(data, "stroke_mimic_units_scores.csv"), _read(data, "stroke_eicu_units_apache.csv")
    ml, el = _read(data, "stroke_mimic_labs.csv"), _read(data, "stroke_eicu_labs.csv")
    ml = ml.loc[:, ~ml.columns.str.match(r"^(stay_id|hospital_admission_id)")]
    el = el.loc[:, ~el.columns.str.match(r"^patientunitstayid")]
    mo, eo = _read(data, "stroke_mimic_oasis.csv"), _read(data, "stroke_eicu_labfree.csv")
    mo = mo.drop(columns=[c for c in ["subject_id", "hadm_id", "stay_id", "oasis", "oasis_prob"] if c in mo])
    mo = mo.add_prefix("o_").rename(columns={"o_icu_stay_id": "icu_stay_id"})
    keep = [c for c in ["first_careunit", "icu_level_first_unit_flag", "sapsii", "sapsii_prob", "oasis", "proc_aneurysm"] if c not in m0]
    m = (m0.merge(ms1[["icu_stay_id"] + keep],
                  on="icu_stay_id", how="left").merge(ml, on="icu_stay_id", how="left").merge(mo, on="icu_stay_id", how="left"))
    keep = [c for c in ["unittype", "apache_iva_aps", "apache_iva_score", "apache_iva_pred_hosp_mort"] if c not in e0]
    e = (e0.merge(es1[["icu_stay_id"] + keep],
                  on="icu_stay_id", how="left").merge(el, on="icu_stay_id", how="left").merge(eo, on="icu_stay_id", how="left"))
    e = pd.concat([e, LF.eicu_oasis(e)], axis=1)
    e["vent_any"] = ((e.aps_vent == 1) | (e.aps_intubated == 1) | (e.mechanical_ventilation_flag == 1)).astype(int)
    for d in (m, e):
        d["ph"] = _phenotype(d); d["y"] = d.hospital_mortality
    t = lambda c: pd.to_datetime(m[c])
    m["win48"] = ((t("icu_intime") >= t("admittime")) & (t("icu_intime") <= t("admittime") + pd.Timedelta("48h"))).astype(int)
    e["win48"] = e.hospitaladmitoffset.between(-2880, 0).astype(int)
    if cohort == "hrr":
        M = m[m.primary_c5_48h_admission_eligible_flag == 1].copy()
        E = e[(e.primary_c5_48h_admission_eligible_flag == 1) & (e.hospital_outcome_known_flag == 1)].copy()
    else:
        M = m[(m.primary_phenotype_eligible_flag == 1) & (m.win48 == 1) & m.y.notna()].copy()
        E = e[(e.primary_phenotype_eligible_flag == 1) & (e.win48 == 1) & (e.hospital_outcome_known_flag == 1)].copy()
    M["lf"] = LF.crossfit_labfree(M, M.y, LF_MIMIC, M.patient_id)
    E["lf"] = LF.crossfit_labfree(E, E.y, LF_EICU, E.hospital_id)
    return M, E, m, e


def markers(d):
    g = lambda c: d[c]
    alb = g("albumin_6h"); lym = g("wbc_6h") * g("lymph_pct_6h") / 100
    o = pd.DataFrame(index=d.index)
    o["HRR"] = d.baseline_hrr
    o["RAR"] = g("rdw_6h") / alb
    o["LAR"] = g("lactate_6h") / alb
    o["RPR"] = g("rdw_6h") / g("platelet_6h")
    o["GLR"] = (g("glucose_6h") / 18) / lym.where(lym > 0)
    o["AnionGap"] = g("sodium_6h") - g("chloride_6h") - g("bicarbonate_6h")
    o["Glucose"] = g("glucose_6h")
    o["BAR"] = g("bun_6h") / alb
    return o.replace([np.inf, -np.inf], np.nan)


def pooled_z(a, b):
    """Winsorise at pooled 1st/99th percentiles and scale by the pooled SD."""
    p = pd.concat([a, b]).dropna(); lo, hi = p.quantile([.01, .99])
    a, b = a.clip(lo, hi), b.clip(lo, hi); p = pd.concat([a, b]).dropna()
    return (a - p.mean()) / p.std(), (b - p.mean()) / p.std(), p.std()


def log_ratio_z(M, E, x, y=None):
    f = lambda D: np.log(D[x].where(D[x] > 0)) - (np.log(D[y].where(D[y] > 0)) if y else 0)
    zm, ze, _ = pooled_z(f(M), f(E))
    return zm, ze


def fit(d, formula, cluster=None):
    """Logistic regression; drops constant covariates; robust (HC0) or hospital-clustered SE."""
    for c in COVL:
        if c in d and d[c].nunique() <= 1:
            formula = re.sub(r"\+\s*" + c + r"(?![A-Za-z0-9_])", "", formula)
    mod = smf.logit(formula, d)
    if cluster is None:
        return mod.fit(disp=0, maxiter=300, cov_type="HC0")
    return mod.fit(disp=0, maxiter=300, cov_type="cluster",
                   cov_kwds={"groups": pd.factorize(d[cluster])[0], "use_correction": True})


def or_row(r, var="z"):
    b, se = r.params[var], r.bse[var]
    return dict(b=b, se=se, p=r.pvalues[var], OR=np.exp(b), lo=np.exp(b - 1.96 * se), hi=np.exp(b + 1.96 * se))


# ---------------------------------------------------------------- fast logistic engine
def design(d, cols):
    """Numeric design matrix with intercept; constant columns dropped. Returns X, names."""
    X = d[cols].astype(float)
    X = X.loc[:, X.nunique() > 1]
    return np.column_stack([np.ones(len(X)), X.values]), ["Intercept"] + list(X.columns)


def fast_logit(X, y, groups=None, w=None, maxit=50, tol=1e-8):
    """Newton-Raphson logistic regression with HC0 (groups=None) or cluster-robust sandwich SE
    (small-sample factor G/(G-1)*(n-1)/(n-k), as statsmodels use_correction=True). Optional frequency
    weights w (bootstrap counts; a cluster drawn twice counts as two clusters). Returns coefficients and SEs.
    Used where thousands of fits are needed (bootstrap, subsampling); agrees with statsmodels."""
    w = np.ones(len(y)) if w is None else np.asarray(w, float)
    keep = w > 0; X, y, w = X[keep], y[keep], w[keep]
    if groups is not None:
        groups = np.asarray(groups)[keep]
    b = np.zeros(X.shape[1])
    for _ in range(maxit):
        p = 1 / (1 + np.exp(-(X @ b))); W = w * p * (1 - p)
        H = X.T @ (X * W[:, None]); g = X.T @ (w * (y - p))
        step = np.linalg.solve(H, g); b += step
        if np.max(np.abs(step)) < tol:
            break
    p = 1 / (1 + np.exp(-(X @ b))); Hinv = np.linalg.inv(X.T @ (X * (w * p * (1 - p))[:, None]))
    sc = X * (y - p)[:, None]
    n, k = w.sum(), X.shape[1]
    if groups is None:
        meat = (sc * w[:, None]).T @ sc
    else:
        G, first = pd.factorize(groups)[0], None
        S = np.zeros((G.max() + 1, X.shape[1])); np.add.at(S, G, sc)
        cw = np.zeros(G.max() + 1); np.maximum.at(cw, G, w)          # copies of each cluster
        ng = cw.sum()
        meat = (S * cw[:, None]).T @ S * ng / (ng - 1) * (n - 1) / (n - k)
    V = Hinv @ meat @ Hinv
    return b, np.sqrt(np.diag(V))
