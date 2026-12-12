"""Reproduction and audit of three published studies.

Liu et al. 2023 (HRR, subarachnoid hemorrhage, MIMIC-IV, Cox)
Huang et al. 2026 (HRR, hemorrhagic stroke, MIMIC-IV and eICU-CRD, Cox)
Chen et al. 2026 (RPR, all stroke, eICU-CRD, logistic; APACHE-IV already in the model)

Usage: python 03_paper_reproduction.py --data ../../data --out ../../results
"""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import argparse, os
import numpy as np, pandas as pd
from statsmodels.duration.hazard_regression import PHReg
from common import *
import labfree as LF

DEMO = ["age", "male_sex", "white_race", "race_unknown"]


def cox(d, cov, x="x", cl=None):
    d = d.dropna(subset=[x, "t_days", "y"] + cov)
    mod = PHReg.from_formula("t_days ~ " + " + ".join([x] + cov), d, status=d.y.values)
    r = mod.fit(groups=pd.factorize(d[cl])[0]) if cl else mod.fit()
    i = r.model.exog_names.index(x)
    return dict(n=len(d), deaths=int(d.y.sum()), est=np.exp(r.params[i]), lo=np.exp(r.params[i] - 1.96 * r.bse[i]),
                hi=np.exp(r.params[i] + 1.96 * r.bse[i]), p=r.pvalues[i])


def logit_est(d, cov, cl=None):
    d = d.dropna(subset=["x", "y"] + cov)
    r = fit(d.assign(z=d.x), "y ~ z" + ("" if not cov else " + " + " + ".join(cov)), cl)
    o = or_row(r); return dict(n=len(d), deaths=int(d.y.sum()), est=o["OR"], lo=o["lo"], hi=o["hi"], p=o["p"])


def huang_cohort(d, db):
    hem = (d.ich_flag == 1) | (d.sah_flag == 1) | (d.other_nich_flag == 1)
    los = d.hospital_los_days if db == "MIMIC-IV" else (d.hospitaldischargeoffset - d.hospitaladmitoffset) / 1440
    P = d[hem & (los >= 2) & (d.age >= 18)].copy()
    P["x"] = P.preicu_hrr.fillna(P.baseline_hrr).fillna(P.first24_hrr); P = P[P.x.notna() & P.y.notna()]
    for a, b in [("plt", "platelet"), ("glu", "glucose"), ("cr", "creatinine"), ("bun", "bun"), ("hco3", "bicarbonate"), ("ca", "calcium"), ("ag", "anion_gap")]:
        P[a] = P[b + "_6h"].fillna(P[b + "_24h"])
    return P


if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("--data", required=True); ap.add_argument("--out", required=True)
    a = ap.parse_args(); os.makedirs(a.out, exist_ok=True)
    _, _, m, e = load_stroke(a.data)
    e = e[e.hospital_outcome_known_flag == 1].copy()          # discharge status known (missing status is not survival)
    for c in ["icu_intime", "dischtime", "deathtime"]:
        m[c] = pd.to_datetime(m[c])
    m["t_days"] = ((m.deathtime.fillna(m.dischtime) - m.icu_intime).dt.total_seconds() / 86400).clip(lower=0.01)
    e["t_days"] = (e.hospitaldischargeoffset / 1440).clip(lower=0.01)
    mk, ek = m.y.notna(), e.y.notna()
    m.loc[mk, "lf"] = LF.crossfit_labfree(m[mk], m.y[mk], LF_MIMIC, m.patient_id[mk])
    e.loc[ek, "lf"] = LF.crossfit_labfree(e[ek], e.y[ek], LF_EICU, e.hospital_id[ek])
    NL = NONLAB; rows = []
    def add(study, db, model, res, sd):
        rows.append(dict(study=study, db=db, model=model, SD=sd, **res,
                         est_perSD=res["est"] ** sd, lo_perSD=res["lo"] ** sd, hi_perSD=res["hi"] ** sd))
    # Liu 2023: SAH, first ICU stay, ICU stay >= 24 h, first Hb/RDW within 24 h after ICU admission, HRR = Hb (g/L)/RDW (%)
    P = m[((m.icd9_sah_flag == 1) | (m.icd10_sah_flag == 1)) & (m.age > 18) & (m.icu_los_days >= 1)].copy()
    P["x"] = P.first24_post_hrr.fillna(P.first24_hrr) * 10; P = P[P.x.notna()]; P["wbc"] = P.wbc_24h; sd = P.x.std()
    m2 = DEMO + ["wbc", "heart_failure", "proc_aneurysm", "vasopressor_flag", "mechanical_ventilation_flag", "gcs_total"]
    Pi = P[P.icu_level_first_unit_flag == 1]
    add("Liu 2023", "MIMIC-IV", "Crude (published 0.861)", cox(P, []), sd)
    add("Liu 2023", "MIMIC-IV", "Age, sex, race (published 0.895)", cox(P, DEMO), sd)
    add("Liu 2023", "MIMIC-IV", "Model II, approximate reconstruction (published 0.887)", cox(P, m2), sd)
    add("Liu 2023", "MIMIC-IV", "Audit: ICU-level units", cox(Pi, m2), sd)
    add("Liu 2023", "MIMIC-IV", "Audit: ICU-level + laboratory-free OASIS", cox(Pi, m2 + ["oasis"]), sd)
    add("Liu 2023", "MIMIC-IV", "Audit: ICU-level + SAPS-II", cox(Pi, m2 + ["sapsii"]), sd)
    pd.DataFrame({"first_unit": ["ICU-level", "step-down"], "n": [int((P.icu_level_first_unit_flag == 1).sum()), int((P.icu_level_first_unit_flag != 1).sum())],
                  "deaths": [int(P.y[P.icu_level_first_unit_flag == 1].sum()), int(P.y[P.icu_level_first_unit_flag != 1].sum())]}).to_csv(f"{a.out}/repro_liu_units.csv", index=False)
    # Huang 2026: hemorrhagic stroke (ICD 430-432/I60-I62), hospital stay >= 48 h, admission HRR (g/dL / %)
    m3 = ["age", "ckd", "diabetes", "plt", "glu", "cr", "bun", "hco3", "ca", "ag"]
    for db, d, full, oas in [("MIMIC-IV", m, "sapsii", "oasis"), ("eICU-CRD", e, "apache_iva_aps", "eicu_oasis")]:
        P = huang_cohort(d, db); sd = P.x.std(); A = P[P.icu_level_first_unit_flag == 1] if db == "MIMIC-IV" else P
        cl = "hospital_id" if db == "eICU-CRD" else None
        add("Huang 2026", db, "Crude (published MIMIC 0.346)", cox(P, []), sd)
        add("Huang 2026", db, "Model 3, approximate reconstruction (published MIMIC 0.510; eICU 0.508)", cox(P, m3), sd)
        add("Huang 2026", db, "Audit: + GCS, MV, vasopressor (ICU-level in MIMIC)", cox(A, m3 + NL, cl=cl), sd)
        add("Huang 2026", db, "Audit: + laboratory-free OASIS", cox(A, m3 + NL + [oas], cl=cl), sd)
        add("Huang 2026", db, "Audit: + full severity score", cox(A, m3 + NL + [full], cl=cl), sd)
        # components: hemoglobin and RDW from the same specimen pair as HRR, same sample, mutually adjusted
        hb = A.preicu_hemoglobin_g_dl.where(A.preicu_hrr.notna()) if "preicu_hemoglobin_g_dl" in A else None
        hb = hb.fillna(A.baseline_hemoglobin_g_dl.where(A.preicu_hrr.isna() & A.baseline_hrr.notna()))
        if "first24_hemoglobin_g_dl" in A:
            hb = hb.fillna(A.first24_hemoglobin_g_dl.where(A.preicu_hrr.isna() & A.baseline_hrr.isna()))
        Q = A.assign(hb=hb); Q["rdw"] = Q.hb / Q.x
        Q = Q.dropna(subset=["t_days", "hb", "rdw"] + m3 + NL + [full]); Q = Q[(Q.hb > 0) & (Q.rdw > 0)]
        for c in ["hb", "rdw"]:
            v = np.log(Q[c]); Q["z_" + c] = (v - v.mean()) / v.std()
        v = np.log(Q.x); Q["z_x"] = (v - v.mean()) / v.std()
        fitc = lambda f: (PHReg.from_formula(f, Q, status=Q.y.values).fit(groups=pd.factorize(Q[cl])[0]) if cl else PHReg.from_formula(f, Q, status=Q.y.values).fit())
        adjf = " + ".join(m3 + NL + [full])
        r0 = fitc("t_days ~ z_x + " + adjf); r1 = fitc("t_days ~ z_hb + z_rdw + " + adjf)
        for lab, rr, i in [("Component sample, full adjustment: log HRR per SD", r0, 0), ("Component sample, full adjustment: log Hb per SD (with RDW)", r1, 0),
                           ("Component sample, full adjustment: log RDW per SD (with Hb)", r1, 1)]:
            rows.append(dict(study="Huang 2026", db=db, model=lab, SD=1.0, n=len(Q), deaths=int(Q.y.sum()), est=np.exp(rr.params[i]),
                             lo=np.exp(rr.params[i] - 1.96 * rr.bse[i]), hi=np.exp(rr.params[i] + 1.96 * rr.bse[i]), p=rr.pvalues[i],
                             est_perSD=np.exp(rr.params[i]), lo_perSD=np.exp(rr.params[i] - 1.96 * rr.bse[i]), hi_perSD=np.exp(rr.params[i] + 1.96 * rr.bse[i])))
    # Chen 2026: all stroke in eICU-CRD, RPR = first RDW within 24 h / platelets x 100, published range 1.16-55
    P = e.copy()
    P["x"] = P.first24_rdw_pct.fillna(P.rdw_6h) / P.platelet_6h.fillna(P.platelet_24h) * 100
    P = P[(P.x >= 1.16) & (P.x <= 55)]
    P["alb"] = P.albumin_6h.fillna(P.albumin_24h); P["hgb"] = P.first24_hemoglobin_g_dl.fillna(P.hgb_6h)
    P["bun_"] = P.bun_6h.fillna(P.bun_24h); P["cr"] = P.creatinine_6h.fillna(P.creatinine_24h); sd = P.x.std()
    adj = ["age", "male_sex", "heart_failure", "malignancy", "diabetes", "alb", "hgb", "bun_", "cr", "gcs_total", "mechanical_ventilation_flag", "apache_iva_score"]
    noalb = [c for c in adj if c != "alb"]
    Pall = e.copy(); Pall["x"] = Pall.first24_rdw_pct.fillna(Pall.rdw_6h) / Pall.platelet_6h.fillna(Pall.platelet_24h) * 100
    Pall = Pall[Pall.x.notna() & np.isfinite(Pall.x)]
    for c in ["alb", "hgb", "bun_", "cr"]:
        Pall[c] = {"alb": Pall.albumin_6h.fillna(Pall.albumin_24h), "hgb": Pall.first24_hemoglobin_g_dl.fillna(Pall.hgb_6h),
                   "bun_": Pall.bun_6h.fillna(Pall.bun_24h), "cr": Pall.creatinine_6h.fillna(Pall.creatinine_24h)}[c]
    add("Chen 2026", "eICU-CRD", "Crude (published 1.068)", logit_est(P, []), sd)
    add("Chen 2026", "eICU-CRD", "Adjusted incl. APACHE-IV (published 1.046)", logit_est(P, adj), sd)
    add("Chen 2026", "eICU-CRD", "Sensitivity: adjusted, no range restriction (n outside 1.16–55 = %d)" % int(((Pall.x < 1.16) | (Pall.x > 55)).sum()),
        logit_est(Pall, adj), sd)
    base_c = [c for c in noalb if c != "apache_iva_score"]
    C = P.dropna(subset=["x", "y"] + base_c + ["apache_iva_score", "apache_iva_aps", "eicu_oasis"])   # one common sample for the audit
    add("Chen 2026", "eICU-CRD", "Audit (common sample): APACHE-IV score, albumin dropped, hospital-clustered SE", logit_est(C, base_c + ["apache_iva_score"], "hospital_id"), sd)
    add("Chen 2026", "eICU-CRD", "Audit (common sample): APACHE IVa APS in place of score", logit_est(C, base_c + ["apache_iva_aps"], "hospital_id"), sd)
    add("Chen 2026", "eICU-CRD", "Audit (common sample): laboratory-free OASIS in place of score", logit_est(C, base_c + ["eicu_oasis"], "hospital_id"), sd)
    R = pd.DataFrame(rows); R.to_csv(f"{a.out}/T3_paper_reproduction.csv", index=False)
    print(R[["study", "db", "model", "n", "deaths", "est", "lo", "hi", "est_perSD", "lo_perSD", "hi_perSD"]].round(3).to_string(index=False))
