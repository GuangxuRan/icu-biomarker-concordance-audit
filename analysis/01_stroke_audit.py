"""Stroke audit: cohort table, adjustment ladder for eight published markers,
mechanism analyses, incremental discrimination and the 105-measure background
replication rate.

Usage: python 01_stroke_audit.py --data ../../data --out ../../results
"""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import argparse, itertools, os
import numpy as np, pandas as pd
from sklearn.metrics import roc_auc_score
from statsmodels.stats.multitest import multipletests
import statsmodels.formula.api as smf
from common import *

SEV = {"MIMIC-IV": ("sapsii", "oasis", "lf", None), "eICU-CRD": ("apache_iva_aps", "eicu_oasis", "lf", "hospital_id")}


def table1(M, E, out):
    def col(d, full, oas):
        q = lambda s: f"{s.median():.0f} ({s.quantile(.25):.0f}–{s.quantile(.75):.0f})"
        nh = (d[["ich_flag", "sah_flag", "other_nich_flag"]] == 1).sum(axis=1)
        p = lambda s: f"{int(s.sum()):,} ({100 * s.mean():.1f})"
        return pd.Series({
            "Patients, n": f"{len(d):,}", "Age, years": q(d.age), "Male sex": p(d.male_sex == 1), "White race": p(d.white_race == 1),
            "Hypertension": p(d.hypertension == 1), "Diabetes": p(d.diabetes == 1), "Atrial fibrillation": p(d.atrial_fibrillation == 1),
            "Heart failure": p(d.heart_failure == 1), "Chronic kidney disease": p(d.ckd == 1), "Malignancy": p(d.malignancy == 1),
            "Ischemic stroke": p(d.ph == "IS"), "Intracerebral hemorrhage": p(d.ph == "ICH"), "Subarachnoid hemorrhage": p(d.ph == "SAH"),
            "Other or unspecified hemorrhage": p(d.ph == "OTHER"), "More than one hemorrhage subtype coded": p(nh > 1),
            "Hemoglobin and RDW within ±6 h": p(d.hgb_6h.notna() & d.rdw_6h.notna()), "Any routine analyte within ±6 h": p(d[A14].notna().any(axis=1)),
            "GCS": q(d.gcs_total),
            "Mechanical ventilation, first 24 h": p(d.mechanical_ventilation_flag == 1), "Vasopressor, first 24 h": p(d.vasopressor_flag == 1),
            "Full severity score": q(d[full]), "Laboratory-free OASIS": q(d[oas]),
            "Albumin measured": p(d.albumin_6h.notna()), "Lactate measured": p(d.lactate_6h.notna()),
            "Differential count measured": p(d.lymph_pct_6h.notna()), "In-hospital death": p(d.y == 1)})
    T = pd.DataFrame({"MIMIC-IV ICU-level": col(M[M.icu_level_first_unit_flag == 1], "sapsii", "oasis"),
                      "MIMIC-IV step-down": col(M[M.icu_level_first_unit_flag != 1], "sapsii", "oasis"),
                      "eICU-CRD": col(E, "apache_iva_aps", "eicu_oasis")})
    T.to_csv(f"{out}/T1_stroke_cohorts.csv")
    cov = pd.DataFrame({"MIMIC-IV": M[A14 + ["albumin_6h", "lactate_6h", "lymph_pct_6h"]].notna().mean(),
                        "MIMIC-IV ICU-level": M[M.icu_level_first_unit_flag == 1][A14 + ["albumin_6h", "lactate_6h", "lymph_pct_6h"]].notna().mean(),
                        "eICU-CRD": E[A14 + ["albumin_6h", "lactate_6h", "lymph_pct_6h"]].notna().mean()})
    cov.to_csv(f"{out}/stroke_lab_coverage.csv")
    units = M.groupby(["first_careunit", "icu_level_first_unit_flag"]).y.agg(["size", "sum"]).reset_index()
    units.to_csv(f"{out}/stroke_mimic_first_units.csv", index=False)


def ladder(M, E, km, ke, out):
    rows = []
    for k in MARKERS:
        zm, ze, sd = pooled_z(km[k], ke[k])
        MM, EE = M.assign(z=zm), E.assign(z=ze)
        d = MM.dropna(subset=["z"] + COVL); rows.append(dict(marker=k, db="MIMIC-IV", step="S1", n=len(d), deaths=int(d.y.sum()), **or_row(fit(d, BASE))))
        d = EE.dropna(subset=["z"] + COVL); rows.append(dict(marker=k, db="eICU-CRD", step="S1", n=len(d), deaths=int(d.y.sum()), **or_row(fit(d, BASE, "hospital_id"))))
        for db, D in [("MIMIC-IV", MM[MM.icu_level_first_unit_flag == 1]), ("eICU-CRD", EE)]:
            full, oas, lf, cl = SEV[db]
            d = D.dropna(subset=["z"] + COVL)
            rows.append(dict(marker=k, db=db, step="S1_icu", n=len(d), deaths=int(d.y.sum()), **or_row(fit(d, BASE, cl))))
            d = D.dropna(subset=["z"] + COVL + NONLAB + [full, oas, lf])
            for st, f in [("S2", BASE), ("S3", NONLAB_F), ("S4_labfree_OASIS", NONLAB_F + " + " + oas),
                          ("S4_labfree_crossfit", NONLAB_F + " + " + lf), ("S4_full", NONLAB_F + " + " + full)]:
                rows.append(dict(marker=k, db=db, step=st, n=len(d), deaths=int(d.y.sum()), **or_row(fit(d, f, cl))))
    L = pd.DataFrame(rows); L.to_csv(f"{out}/T2_marker_ladder.csv", index=False)
    B = L.pivot_table(index=["marker", "db"], columns="step", values="b")
    frac = pd.DataFrame({"OASIS_from_S2": (B.S2 - B.S4_labfree_OASIS) / (B.S2 - B.S4_full),
                         "crossfit_from_S2": (B.S2 - B.S4_labfree_crossfit) / (B.S2 - B.S4_full),
                         "OASIS_from_S3": (B.S3 - B.S4_labfree_OASIS) / (B.S3 - B.S4_full),
                         "crossfit_from_S3": (B.S3 - B.S4_labfree_crossfit) / (B.S3 - B.S4_full)})
    frac.to_csv(f"{out}/marker_labfree_attenuation_fraction.csv")
    print("median share of full-score attenuation reproduced:", frac.median().round(2).to_dict())
    return L


def ratio_decomposition(M, E, out):
    for d in (M, E):
        d["LYM"] = (d.wbc_6h * d.lymph_pct_6h / 100).where(lambda s: s > 0)
    comp = {"HRR": ("hgb_6h", "rdw_6h"), "RAR": ("rdw_6h", "albumin_6h"), "LAR": ("lactate_6h", "albumin_6h"),
            "RPR": ("rdw_6h", "platelet_6h"), "GLR": ("glucose_6h", "LYM"), "BAR": ("bun_6h", "albumin_6h")}
    from scipy import stats
    res = []
    for k, (a, b) in comp.items():
        for db, D, cl in [("MIMIC-IV", M[M.icu_level_first_unit_flag == 1], None), ("eICU-CRD", E, "hospital_id")]:
            d = D.dropna(subset=[a, b] + COVL).copy(); d = d[(d[a] > 0) & (d[b] > 0)]
            sds = {}
            for c in (a, b):
                v = np.log(d[c]); v = v.clip(*v.quantile([.01, .99])); sds[c] = v.std(); d["l_" + c] = (v - v.mean()) / v.std()
            r = fit(d, f"y ~ l_{a} + l_{b} + " + " + ".join(COVL), cl)
            ga = np.array([1 / sds[a], 1 / sds[b]]); V = r.cov_params().loc[["l_" + a, "l_" + b], ["l_" + a, "l_" + b]].values
            z = (r.params["l_" + a] / sds[a] + r.params["l_" + b] / sds[b]) / np.sqrt(ga @ V @ ga)
            res.append(dict(marker=k, db=db, n=len(d), numerator=a, OR_num=np.exp(r.params["l_" + a]),
                            lo_num=np.exp(r.conf_int().loc["l_" + a, 0]), hi_num=np.exp(r.conf_int().loc["l_" + a, 1]), p_num=r.pvalues["l_" + a],
                            denominator=b, OR_den=np.exp(r.params["l_" + b]), lo_den=np.exp(r.conf_int().loc["l_" + b, 0]),
                            hi_den=np.exp(r.conf_int().loc["l_" + b, 1]), p_den=r.pvalues["l_" + b], p_ratio_constraint=2 * stats.norm.sf(abs(z))))
    pd.DataFrame(res).to_csv(f"{out}/mech_ratio_decomposition.csv", index=False)


def measurement_selection(M, E, out):
    rows = []
    for db, d in [("MIMIC-IV", M[M.icu_level_first_unit_flag == 1]), ("eICU-CRD", E)]:
        d = d[d[A14].notna().any(axis=1)]          # patients with any routine analyte recorded in the window
        sev = "sapsii" if db == "MIMIC-IV" else "apache_iva_aps"
        for lab in ["albumin_6h", "lactate_6h", "lymph_pct_6h"]:
            m = d[lab].notna()
            hosp = d.assign(m=m).groupby("hospital_id").m.mean() * 100 if db == "eICU-CRD" else None
            rows.append(dict(db=db, lab=lab, n=len(d), measured=int(m.sum()), pct_measured=100 * m.mean(),
                             mort_measured=100 * d.y[m].mean(), mort_not=100 * d.y[~m].mean(),
                             sev_measured=d[sev][m].median(), sev_not=d[sev][~m].median(),
                             hosp_pct_median=np.nan if hosp is None else hosp.median(),
                             hosp_pct_q1=np.nan if hosp is None else hosp.quantile(.25), hosp_pct_q3=np.nan if hosp is None else hosp.quantile(.75)))
    pd.DataFrame(rows).to_csv(f"{out}/mech_measurement_selection.csv", index=False)


def coding_interaction(E, e_all, km, ke, out):
    s = e_all.stroke_diagnosis_string_list.fillna("").str.lower()
    hem = e_all[e_all.stroke_type == 0].assign(sdh=s.str.contains("subdural|epidural"))
    p_h = hem.assign(u=((hem.other_unspecified_only_flag == 1) & (~hem.sdh)).astype(int)).groupby("hospital_id").u.mean().rename("p_h")
    E2 = E.join(p_h, on="hospital_id"); ctr = E2[E2.ph != "IS"].p_h.mean()
    rows = []
    def one(label, D, z):
        for adj, f0 in [("published covariates", BASE), ("+ APACHE APS", NONLAB_F + " + apache_iva_aps")]:
            need = ["z", "p_h"] + COVL + (NONLAB + ["apache_iva_aps"] if adj != "published covariates" else [])
            d = D.assign(z=z).dropna(subset=need).copy(); d["pu10"] = (d.p_h - ctr) * 10
            r = fit(d, f0.replace("y ~ z", "y ~ z*pu10"), "hospital_id")
            rows.append(dict(marker=label[0], population=label[1], adjustment=adj, n=len(d), hospitals=d.hospital_id.nunique(),
                             **{k: v for k, v in or_row(r, "z:pu10").items()}))
    for k in MARKERS:
        _, ze, _ = pooled_z(km[k], ke[k])
        one((k, "hemorrhage"), E2[E2.ph != "IS"], ze); one((k, "ischemic (negative control)"), E2[E2.ph == "IS"], ze)
    for c in ["hgb_6h", "rdw_6h"]:
        _, ze = log_ratio_z(M_GLOBAL, E2, c)
        one((c.replace("_6h", ""), "hemorrhage"), E2[E2.ph != "IS"], ze)
    pd.DataFrame(rows).to_csv(f"{out}/mech_hospital_coding_interaction.csv", index=False)


def delta_auroc(M, E, km, ke, out, B=500):
    rng = np.random.default_rng(20261207)
    def one(d, score, multi):
        d = d.dropna(subset=[score, "z", "y"]).copy(); p = d[score].clip(1e-4, 1 - 1e-4); d["lp"] = np.log(p / (1 - p))
        gid = pd.factorize(d.hospital_id)[0] if multi else np.arange(len(d)); fold = gid % 10 if multi else rng.integers(0, 10, len(d))
        pa, pb = np.zeros(len(d)), np.zeros(len(d))
        for f in range(10):
            tr, te = d[fold != f], d[fold == f]
            pa[fold == f] = smf.logit("y ~ lp", tr).fit(disp=0).predict(te); pb[fold == f] = smf.logit("y ~ lp + z", tr).fit(disp=0).predict(te)
        y = d.y.values; ug = np.unique(gid); mem = {g: np.where(gid == g)[0] for g in ug} if multi else None; ds = []
        for _ in range(B):
            pk = rng.choice(ug, len(ug)); idx = np.concatenate([mem[g] for g in pk]) if multi else pk
            if y[idx].min() != y[idx].max(): ds.append(roc_auc_score(y[idx], pb[idx]) - roc_auc_score(y[idx], pa[idx]))
        return len(d), roc_auc_score(y, pa), roc_auc_score(y, pb) - roc_auc_score(y, pa), *np.percentile(ds, [2.5, 97.5])
    rows = []
    for k in MARKERS:
        zm, ze, _ = pooled_z(km[k], ke[k])
        rows.append((k, "MIMIC-IV ICU-level; SAPS-II", *one(M.assign(z=zm)[M.icu_level_first_unit_flag == 1], "sapsii_prob", False)))
        rows.append((k, "eICU-CRD; APACHE IVa", *one(E.assign(z=ze), "apache_iva_pred_hosp_mort", True)))
    pd.DataFrame(rows, columns=["marker", "benchmark", "n", "AUROC_benchmark", "dAUROC", "lo", "hi"]).to_csv(f"{out}/delta_AUROC.csv", index=False)


def background(M, E, out, tag="stroke"):
    rows = []
    for x, y_ in [(s, None) for s in A14] + list(itertools.combinations(A14, 2)):
        zm, ze = log_ratio_z(M, E, x, y_)
        name = x.replace("_6h", "") + ("/" + y_.replace("_6h", "") if y_ else "")
        MM, EE = M.assign(z=zm), E.assign(z=ze)
        d = MM.dropna(subset=["z"] + COVL); r = fit(d, BASE); rows.append((name, "MIMIC-IV", "S1", r.params.z, r.bse.z, r.pvalues.z, len(d), int(d.y.sum())))
        d = EE.dropna(subset=["z"] + COVL); r = fit(d, BASE, "hospital_id"); rows.append((name, "eICU-CRD", "S1", r.params.z, r.bse.z, r.pvalues.z, len(d), int(d.y.sum())))
        for db, D in [("MIMIC-IV", MM[MM.icu_level_first_unit_flag == 1]), ("eICU-CRD", EE)]:
            full, oas, lf, cl = SEV[db]
            d = D.dropna(subset=["z"] + COVL); r = fit(d, BASE, cl); rows.append((name, db, "S1_icu", r.params.z, r.bse.z, r.pvalues.z, len(d), int(d.y.sum())))
            d = D.dropna(subset=["z"] + COVL + NONLAB + [full, oas, lf])
            for st, f in [("S2", BASE), ("S3", NONLAB_F), ("S4_labfree_OASIS", NONLAB_F + " + " + oas), ("S4_labfree_crossfit", NONLAB_F + " + " + lf), ("S4_full", NONLAB_F + " + " + full)]:
                r = fit(d, f, cl); rows.append((name, db, st, r.params.z, r.bse.z, r.pvalues.z, len(d), int(d.y.sum())))
    F = pd.DataFrame(rows, columns=["measure", "db", "step", "b", "se", "p", "n", "deaths"]); F.to_csv(f"{out}/background_{tag}_105.csv", index=False)
    summarise(F, out, tag)


def summarise(F, out, tag):
    W = F.pivot_table(index="measure", columns=["db", "step"], values=["b", "p"])
    res = []
    for st in [x for x in ["S1", "S1_icu", "S2", "S3", "S4_labfree_OASIS", "S4_labfree_crossfit", "S4_full"] if ("p", "MIMIC-IV", x) in W.columns]:
        sM, sE = W[("p", "MIMIC-IV", st)] < .05, W[("p", "eICU-CRD", st)] < .05
        same = np.sign(W[("b", "MIMIC-IV", st)]) == np.sign(W[("b", "eICU-CRD", st)])
        qM = multipletests(W[("p", "MIMIC-IV", st)], method="fdr_bh")[0]; qE = multipletests(W[("p", "eICU-CRD", st)], method="fdr_bh")[0]
        rep = W.index[sM & sE & same]
        single = ~W.index.str.contains("/")
        res.append(dict(step=st, MIMIC_sig=sM.mean(), eICU_sig=sE.mean(), replicated=(sM & sE & same).mean(),
                        n_rep_single=int((sM & sE & same)[single].sum()), n_rep_ratio=int((sM & sE & same)[~single].sum()),
                        replicated_FDR_intersection=(qM & qE & same).mean(), n_replicated=len(rep),
                        n_with_glucose_wbc_rdw_inr=sum(any(k in s.split("/") for k in ["glucose", "wbc", "rdw", "inr"]) for s in rep),
                        median_absOR_MIMIC=np.exp(abs(W[("b", "MIMIC-IV", st)])).median(), median_absOR_eICU=np.exp(abs(W[("b", "eICU-CRD", st)])).median()))
    S = pd.DataFrame(res); S.to_csv(f"{out}/background_{tag}_summary.csv", index=False); print(S.round(3).to_string(index=False))


if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("--data", required=True); ap.add_argument("--out", required=True)
    ap.add_argument("--cohort", default="all", choices=["all", "hrr"])
    a = ap.parse_args(); os.makedirs(a.out, exist_ok=True)
    M, E, m_all, e_all = load_stroke(a.data, a.cohort); M_GLOBAL = M
    fl = []
    for db, d in [("MIMIC-IV", m_all), ("eICU-CRD", e_all)]:
        ok = d.hospital_outcome_known_flag == 1 if "hospital_outcome_known_flag" in d else d.y.notna()
        for lab, msk in [("index stays in export", d.index == d.index), ("stroke phenotype eligible", d.primary_phenotype_eligible_flag == 1),
                         ("+ ICU admission within 48 h of hospital admission", (d.primary_phenotype_eligible_flag == 1) & (d.win48 == 1)),
                         ("+ outcome known (primary cohort)", (d.primary_phenotype_eligible_flag == 1) & (d.win48 == 1) & ok),
                         ("+ hemoglobin/RDW pair within ±6 h (HRR-gated sensitivity cohort)", (d.primary_c5_48h_admission_eligible_flag == 1) & ok)]:
            fl.append(dict(db=db, step=lab, n=int(msk.sum()), deaths=int(d.y[msk].sum())))
    pd.DataFrame(fl).to_csv(f"{a.out}/stroke_flow.csv", index=False)
    print("stroke cohorts:", len(M), int(M.y.sum()), (M.icu_level_first_unit_flag == 1).sum(), len(E), int(E.y.sum()), E.hospital_id.nunique())
    km, ke = markers(M), markers(E)
    table1(M, E, a.out); ladder(M, E, km, ke, a.out); ratio_decomposition(M, E, a.out); measurement_selection(M, E, a.out)
    coding_interaction(E, e_all, km, ke, a.out); delta_auroc(M, E, km, ke, a.out); background(M, E, a.out, "stroke")
