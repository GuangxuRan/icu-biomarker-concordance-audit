"""Sepsis: the same 105-measure background replication analysis, full cohorts and
subsamples matched to the stroke analysis samples in size and number of deaths, and an
Hb/RDW-gated sensitivity cohort.

Usage: python 02_sepsis_background.py --data ../../data --out ../../results --stroke_bg <stroke results>/background_stroke_105.csv [--B 100]
"""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import argparse, itertools, os
import numpy as np, pandas as pd
from sklearn.metrics import roc_auc_score
from common import *
import labfree as LF

SEV = {"MIMIC-IV": ("sapsii", "oasis", "lf", None), "eICU-CRD": ("apache_iva_aps", "eicu_oasis", "lf", "hospital_id")}


def load_sepsis(data):
    M = pd.read_csv(os.path.join(data, "sepsis_mimic.csv"), low_memory=False)
    E = pd.read_csv(os.path.join(data, "sepsis_eicu.csv"), low_memory=False)
    for d in (M, E):
        d["y"] = pd.to_numeric(d.hospital_mortality, errors="coerce")
    M, E = M[M.y.notna()].reset_index(drop=True), E[E.y.notna()].reset_index(drop=True)
    E = pd.concat([E, LF.eicu_oasis(E)], axis=1)
    E["vent_any"] = ((E.aps_vent == 1) | (E.aps_intubated == 1) | (E.mechanical_ventilation_flag == 1)).astype(int)
    E["icu_level_first_unit_flag"] = 1
    return M, E


def run(M, E, steps, with_lf=True):
    rows = []
    for x, y_ in [(s, None) for s in A14] + list(itertools.combinations(A14, 2)):
        zm, ze = log_ratio_z(M, E, x, y_)
        name = x.replace("_6h", "") + ("/" + y_.replace("_6h", "") if y_ else "")
        MM, EE = M.assign(z=zm), E.assign(z=ze)
        if "S1" in steps:
            d = MM.dropna(subset=["z"] + COVL); r = fit(d, BASE); rows.append((name, "MIMIC-IV", "S1", r.params.z, r.pvalues.z))
            d = EE.dropna(subset=["z"] + COVL); r = fit(d, BASE, "hospital_id"); rows.append((name, "eICU-CRD", "S1", r.params.z, r.pvalues.z))
        for db, D in [("MIMIC-IV", MM[MM.icu_level_first_unit_flag == 1]), ("eICU-CRD", EE)]:
            full, oas, lf, cl = SEV[db]
            if "S1_icu" in steps:
                d = D.dropna(subset=["z"] + COVL); r = fit(d, BASE, cl); rows.append((name, db, "S1_icu", r.params.z, r.pvalues.z))
            need = ["z"] + COVL + NONLAB + [full, oas] + ([lf] if with_lf else [])
            d = D.dropna(subset=need)
            for st, f in [("S2", BASE), ("S3", NONLAB_F), ("S4_labfree_OASIS", NONLAB_F + " + " + oas), ("S4_labfree_crossfit", NONLAB_F + " + " + lf),
                          ("S4_full", NONLAB_F + " + " + full)]:
                if st in steps:
                    r = fit(d, f, cl); rows.append((name, db, st, r.params.z, r.pvalues.z))
    return pd.DataFrame(rows, columns=["measure", "db", "step", "b", "p"])


def run_fast(M, E, steps):
    """Same models as run() (no cross-fitted score) with the fast Newton/sandwich engine; used for subsamples."""
    rows = []
    for x, y_ in [(s, None) for s in A14] + list(itertools.combinations(A14, 2)):
        zm, ze = log_ratio_z(M, E, x, y_)
        name = x.replace("_6h", "") + ("/" + y_.replace("_6h", "") if y_ else "")
        MM, EE = M.assign(z=zm), E.assign(z=ze)
        def one(d, cols, cl, db, st):
            X, nm = design(d, ["z"] + cols); b, se = fast_logit(X, d.y.values.astype(float), None if cl is None else d[cl].values)
            from scipy import stats
            rows.append((name, db, st, b[1], 2 * stats.norm.sf(abs(b[1] / se[1])), len(d), int(d.y.sum())))
        if "S1" in steps:
            one(MM.dropna(subset=["z"] + COVL), COVL, None, "MIMIC-IV", "S1"); one(EE.dropna(subset=["z"] + COVL), COVL, "hospital_id", "eICU-CRD", "S1")
        for db, D in [("MIMIC-IV", MM[MM.icu_level_first_unit_flag == 1]), ("eICU-CRD", EE)]:
            full, oas, lf, cl = SEV[db]
            d = D.dropna(subset=["z"] + COVL + NONLAB + [full, oas])
            for st, cols in [("S2", COVL), ("S3", COVL + NONLAB), ("S4_labfree_OASIS", COVL + NONLAB + [oas]), ("S4_full", COVL + NONLAB + [full])]:
                if st in steps:
                    one(d, cols, cl, db, st)
    return pd.DataFrame(rows, columns=["measure", "db", "step", "b", "p", "n", "deaths"])


def rep_rate(F, st):
    W = F.pivot_table(index="measure", columns=["db", "step"], values=["b", "p"])
    ok = (W[("p", "MIMIC-IV", st)] < .05) & (W[("p", "eICU-CRD", st)] < .05) & (np.sign(W[("b", "MIMIC-IV", st)]) == np.sign(W[("b", "eICU-CRD", st)]))
    return ok.mean()


def table1_sepsis(M, E, out):
    """Baseline characteristics of the sepsis cohorts (same definitions as stroke Table 1)."""
    q = lambda s: f"{s.median():.0f} ({s.quantile(.25):.0f}–{s.quantile(.75):.0f})"
    p = lambda s: f"{int(s.sum()):,} ({100 * s.mean():.1f})"
    def col(d, full, oas):
        return pd.Series({
            "Patients, n": f"{len(d):,}", "Age, years": q(d.age), "Male sex": p(d.male_sex == 1), "White race": p(d.white_race == 1),
            "Hypertension": p(d.hypertension == 1), "Diabetes": p(d.diabetes == 1), "Atrial fibrillation": p(d.atrial_fibrillation == 1),
            "Heart failure": p(d.heart_failure == 1), "Chronic kidney disease": p(d.ckd == 1), "Malignancy": p(d.malignancy == 1),
            "GCS": q(d.gcs_total), "Mechanical ventilation, first 24 h": p(d.mechanical_ventilation_flag == 1),
            "Vasopressor, first 24 h": p(d.vasopressor_flag == 1), "Full severity score": q(d[full]), "Laboratory-free OASIS": q(d[oas]),
            "Albumin measured": p(d.albumin_6h.notna()), "Lactate measured": p(d.lactate_6h.notna()),
            "Differential count measured": p(d.lymph_pct_6h.notna()), "In-hospital death": p(d.y == 1)})
    pd.DataFrame({"Sepsis MIMIC-IV": col(M, "sapsii", "oasis"), "Sepsis eICU-CRD": col(E, "apache_iva_aps", "eicu_oasis")}).to_csv(f"{out}/sepsis_table1.csv")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("--data", required=True); ap.add_argument("--out", required=True)
    ap.add_argument("--B", type=int, default=100); ap.add_argument("--stroke_bg", required=True, help="background_stroke_105.csv from 01_stroke_audit.py")
    a = ap.parse_args(); os.makedirs(a.out, exist_ok=True)
    M, E = load_sepsis(a.data)
    # cohort description, laboratory coverage and measurement selection
    Mi = M[M.icu_level_first_unit_flag == 1]
    auc = lambda d, c: roc_auc_score(d.dropna(subset=[c]).y, d.dropna(subset=[c])[c])
    M["lf"] = LF.crossfit_labfree(M, M.y, LF_MIMIC, M.patient_id); E["lf"] = LF.crossfit_labfree(E, E.y, LF_EICU, E.hospital_id)
    Mi = M[M.icu_level_first_unit_flag == 1]
    pd.DataFrame({"n": [len(M), len(Mi), len(E)], "deaths": [M.y.sum(), Mi.y.sum(), E.y.sum()], "mortality": [M.y.mean(), Mi.y.mean(), E.y.mean()],
                  "hospitals": [1, 1, E.hospital_id.nunique()],
                  "AUROC_full": [np.nan, auc(Mi, "sapsii"), auc(E, "apache_iva_aps")], "AUROC_OASIS": [np.nan, auc(Mi, "oasis"), auc(E, "eicu_oasis")],
                  "AUROC_crossfit": [np.nan, auc(Mi, "lf"), auc(E, "lf")]},
                 index=["MIMIC-IV all", "MIMIC-IV ICU-level", "eICU-CRD"]).to_csv(f"{a.out}/sepsis_cohorts.csv")
    pd.DataFrame({"MIMIC-IV ICU-level": Mi[A14 + ["albumin_6h", "lactate_6h"]].notna().mean(), "eICU-CRD": E[A14 + ["albumin_6h", "lactate_6h"]].notna().mean()}).to_csv(f"{a.out}/sepsis_lab_coverage.csv")
    rows = []
    for db, d in [("MIMIC-IV", Mi), ("eICU-CRD", E)]:
        d = d[d[A14].notna().any(axis=1)]
        for lab in ["albumin_6h", "lactate_6h", "lymph_pct_6h"]:
            m = d[lab].notna(); hosp = d.assign(m=m).groupby("hospital_id").m.mean() * 100 if db == "eICU-CRD" else None
            rows.append(dict(db=db, lab=lab, n=len(d), pct_measured=100 * m.mean(), mort_measured=100 * d.y[m].mean(), mort_not=100 * d.y[~m].mean(),
                             hosp_pct_median=np.nan if hosp is None else hosp.median(), hosp_pct_q1=np.nan if hosp is None else hosp.quantile(.25),
                             hosp_pct_q3=np.nan if hosp is None else hosp.quantile(.75)))
    pd.DataFrame(rows).to_csv(f"{a.out}/sepsis_measurement_selection.csv", index=False)
    table1_sepsis(M, E, a.out)
    # full cohorts
    F = run(M, E, ["S1", "S1_icu", "S2", "S3", "S4_labfree_OASIS", "S4_labfree_crossfit", "S4_full"])
    F.to_csv(f"{a.out}/background_sepsis_105.csv", index=False)
    import importlib; s1 = importlib.import_module("01_stroke_audit"); s1.summarise(F, a.out, "sepsis")
    # Hb/RDW-gated sensitivity cohort (same gate as the HRR-gated stroke sensitivity analysis)
    gM = M[M.hgb_6h.notna() & M.rdw_6h.notna()]; gE = E[E.hgb_6h.notna() & E.rdw_6h.notna()]
    G = run(gM, gE, ["S1", "S2", "S3", "S4_labfree_OASIS", "S4_full"], with_lf=False)
    G.to_csv(f"{a.out}/background_sepsis_hbrdw_gated_105.csv", index=False); s1.summarise(G, a.out, "sepsis_hbrdw_gated")
    pd.DataFrame({"n": [len(gM), len(gE)], "deaths": [int(gM.y.sum()), int(gE.y.sum())]}, index=["MIMIC-IV", "eICU-CRD"]).to_csv(f"{a.out}/sepsis_hbrdw_gated_n.csv")
    # subsamples matched to the stroke analysis samples: median n and deaths of the stroke S1 models,
    # drawn separately among deaths and survivors (same events and same size)
    SB = pd.read_csv(a.stroke_bg); tgt = SB[SB.step == "S1"].groupby("db")[["n", "deaths"]].median().round().astype(int)
    rng = np.random.default_rng(20261208); res = []
    def draw(D, n, k):
        d1 = D[D.y == 1].sample(n=k, random_state=int(rng.integers(1e9))); d0 = D[D.y == 0].sample(n=n - k, random_state=int(rng.integers(1e9)))
        return pd.concat([d1, d0])
    for b in range(a.B):
        Ms = draw(M, *tgt.loc["MIMIC-IV"]); Es = draw(E, *tgt.loc["eICU-CRD"])
        Fb = run_fast(Ms, Es, ["S1", "S3", "S4_labfree_OASIS", "S4_full"])
        r = {st: rep_rate(Fb, st) for st in ["S1", "S3", "S4_labfree_OASIS", "S4_full"]}
        r.update(rep=b, n_mimic=len(Ms), deaths_mimic=int(Ms.y.sum()), n_eicu=len(Es), deaths_eicu=int(Es.y.sum()),
                 hospitals_eicu=Es.hospital_id.nunique(), stepdown_mimic=int((Ms.icu_level_first_unit_flag != 1).sum()))
        res.append(r)
        if b % 10 == 0: print(b, {k: round(v, 3) for k, v in r.items() if k.startswith("S")}, flush=True)
    R = pd.DataFrame(res); R.to_csv(f"{a.out}/background_sepsis_sizematched_reps.csv", index=False)
    S = R[["S1", "S3", "S4_labfree_OASIS", "S4_full"]].agg(["mean", lambda s: s.quantile(.025), lambda s: s.quantile(.975)]).T; S.columns = ["mean", "p2.5", "p97.5"]
    S["target_n_mimic"], S["target_deaths_mimic"] = tgt.loc["MIMIC-IV"].tolist()
    S["target_n_eicu"], S["target_deaths_eicu"] = tgt.loc["eICU-CRD"].tolist()
    S.to_csv(f"{a.out}/background_sepsis_sizematched_summary.csv"); print(S.round(3))
