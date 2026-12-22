"""Severity-proxy null for the background concordance rate (stroke).

Question: how often would a laboratory measure meet the replication rule (P<.05 in both databases,
same sign) if it carried no information about in-hospital death beyond illness severity?

Within each database, the whole row of 14 routine analytes is moved between patients of the same
stratum (unit level x quantile of a severity score). This keeps each analyte's distribution, the
correlations among analytes (so the 91 log ratios keep their structure), the missingness pattern of
each row, and the association of the analytes with severity at stratum level. It removes any
association with death that does not run through the stratifying variables. All 105 measures are
then refitted with the models of the main analysis, and the replication rule is applied. Repeating
this B times gives the concordance expected if the analytes were nothing more than severity proxies.

Outputs (in --out):
  null_<by><strata>_reps.csv      one row per permutation: concordance, same-direction share and
                                  concordant analytes (of 14) at each step
  null_<by><strata>_summary.csv   observed value, null mean, 2.5th/97.5th percentiles, excess
                                  (observed - null mean) and permutation P (one-sided)
  effective_measures.csv          effective number of independent measures among the 105
                                  (eigenvalue methods of Li & Ji 2005 and Nyholt 2004), per database

Usage (same data folder as run_all.py; add --population sepsis for the sepsis cohorts):
  python 06_null_permutation.py --data <data> --out <results>/null --B 200 --strata 10 --by full
  python 06_null_permutation.py --data <data> --out <results>/null --B 200 --strata 20 --by full
  python 06_null_permutation.py --data <data> --out <results>/null --B 200 --strata 10 --by oasis
  python 06_null_permutation.py --data <data> --out <results>/null --B 50  --by none
--by full  : strata from SAPS-II (MIMIC-IV) / APACHE IVa APS (eICU-CRD)   [primary]
--by oasis : strata from laboratory-free OASIS                             [sensitivity]
--by none  : unit level only (MIMIC-IV) / whole database (eICU-CRD)        [complete null, sanity check]
--by full_hosp : as full, but in eICU-CRD strata are hospital x tertile of APACHE IVa APS, so laboratory rows stay
             within their hospital                                     [hospital-structure sensitivity]
--population sepsis : the sepsis cohorts of 02_sepsis_background.py (full cohorts), same models and strata.
Output names then start with null_sepsis_ and effective_measures_sepsis.csv.
"""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import argparse, itertools, time
import numpy as np, pandas as pd
from scipy import stats
from common import A14, COVL, NONLAB, load_stroke, log_ratio_z, design, fast_logit

SEV = {"MIMIC-IV": ("sapsii", "oasis", None), "eICU-CRD": ("apache_iva_aps", "eicu_oasis", "hospital_id")}
STEPS = ["S1", "S2", "S3", "S4_labfree_OASIS", "S4_full"]
PAIRS = [(s, None) for s in A14] + list(itertools.combinations(A14, 2))
NAMES = [x.replace("_6h", "") + ("/" + y.replace("_6h", "") if y else "") for x, y in PAIRS]
ANALYTE = np.array(["/" not in n for n in NAMES])


def measure_matrices(M, E):
    """105 pooled-standardised measures for each database (rows = patients, same order as M / E)."""
    zm, ze = {}, {}
    for (x, y), name in zip(PAIRS, NAMES):
        a, b = log_ratio_z(M, E, x, y)
        zm[name], ze[name] = a.values, b.values
    return pd.DataFrame(zm, index=M.index)[NAMES], pd.DataFrame(ze, index=E.index)[NAMES]


def model_sets(M, E):
    """For each database and step: positions of the rows used, covariate design (without z), outcome
    and cluster labels. Samples follow 04_background_bootstrap.py: S1 in all units (MIMIC-IV) with the
    S1 covariates; S2 (S1 covariates), S3 and S4 in ICU-level units on one fixed sample per database, so that
    S2 separates the change of sample and units from the change of adjustment."""
    sets = {}
    for db, D in [("MIMIC-IV", M), ("eICU-CRD", E)]:
        full, oas, cl = SEV[db]
        icu = (D.icu_level_first_unit_flag == 1).values if db == "MIMIC-IV" else np.ones(len(D), bool)
        ok1 = D[COVL].notna().all(axis=1).values
        ok4 = icu & D[COVL + NONLAB + [full, oas]].notna().all(axis=1).values
        for st, ok, cols in [("S1", ok1, COVL), ("S2", ok4, COVL), ("S3", ok4, COVL + NONLAB), ("S4_labfree_OASIS", ok4, COVL + NONLAB + [oas]),
                             ("S4_full", ok4, COVL + NONLAB + [full])]:
            pos = np.where(ok)[0]
            X, _ = design(D.iloc[pos], cols)
            g = D.iloc[pos][cl].values if cl else None
            sets[(db, st)] = (pos, X, D.iloc[pos].y.values.astype(float), g)
    return sets


def fit_all(Z, sets, db):
    """b and two-sided P for z in every measure x step of one database. Z: n x 105 array."""
    out = {}
    for st in STEPS:
        pos, Xc, y, g = sets[(db, st)]
        Zs = Z[pos]
        for j in range(Zs.shape[1]):
            keep = ~np.isnan(Zs[:, j])
            X = np.column_stack([Xc[keep, :1], Zs[keep, j], Xc[keep, 1:]])
            try:
                b, se = fast_logit(X, y[keep], None if g is None else g[keep])
                out[(j, st)] = (b[1], 2 * stats.norm.sf(abs(b[1] / se[1])))
            except np.linalg.LinAlgError:
                out[(j, st)] = (np.nan, np.nan)
    return out


def score(fm, fe):
    """Concordance, same-direction share and concordant analytes at each step."""
    res = {}
    for st in STEPS:
        bm = np.array([fm[(j, st)][0] for j in range(len(NAMES))]); pm = np.array([fm[(j, st)][1] for j in range(len(NAMES))])
        be = np.array([fe[(j, st)][0] for j in range(len(NAMES))]); pe = np.array([fe[(j, st)][1] for j in range(len(NAMES))])
        same = np.sign(bm) == np.sign(be)
        conc = (pm < .05) & (pe < .05) & same
        res[f"{st}_concordant"] = conc.mean()
        res[f"{st}_same_direction"] = same.mean()
        res[f"{st}_concordant_analytes14"] = int(conc[ANALYTE].sum())
    return res


def strata(D, db, by, q):
    """Integer stratum label for every row of one database."""
    unit = D.icu_level_first_unit_flag.fillna(0).astype(int).values if db == "MIMIC-IV" else np.zeros(len(D), int)
    if by == "none":
        return unit
    col = SEV[db][1] if by == "oasis" else SEV[db][0]
    if by == "full_hosp" and db == "eICU-CRD":
        # hospital x tertile of the full score: permutation never moves laboratory rows between hospitals
        s = D[col]; t = np.full(len(D), -1); ok = s.notna().values
        t[ok] = pd.qcut(s[ok].rank(method="first"), 3, labels=False)
        return pd.factorize(pd.Series(D.hospital_id.astype(str).values) + "_" + pd.Series(t).astype(str))[0]
    s = D[col]
    lab = np.full(len(D), -1)                                   # missing score: its own stratum
    ok = s.notna().values
    lab[ok] = pd.qcut(s[ok].rank(method="first"), q, labels=False)
    return unit * (q + 1) + lab + 1


def permute_within(labels, rng):
    """Index array that shuffles rows within each stratum."""
    idx = np.arange(len(labels))
    for s in np.unique(labels):
        w = np.where(labels == s)[0]
        idx[w] = rng.permutation(w)
    return idx


def effective_measures(Z):
    C = pd.DataFrame(Z).corr(min_periods=200).values
    C = np.nan_to_num(C, nan=0.0); np.fill_diagonal(C, 1.0)
    lam = np.clip(np.linalg.eigvalsh(C), 0, None)
    li_ji = float(np.sum((lam >= 1) + (lam - np.floor(lam))))
    m = len(lam); nyholt = float(1 + (m - 1) * (1 - np.var(lam, ddof=1) / m))
    return li_ji, nyholt


def run(M, E, out, B=200, q=10, by="full", seed=20261219, pop="stroke"):
    os.makedirs(out, exist_ok=True)
    pre = "" if pop == "stroke" else pop + "_"
    ZM, ZE = measure_matrices(M, E)
    sets = model_sets(M, E)
    zm, ze = ZM.values, ZE.values

    pd.DataFrame([dict(db=db, n_measures=Z.shape[1], meff_li_ji=a, meff_nyholt=b)
                  for db, Z in [("MIMIC-IV", zm), ("eICU-CRD", ze)] for a, b in [effective_measures(Z)]]
                 ).to_csv(f"{out}/effective_measures{'' if not pre else '_' + pop}.csv", index=False)

    t0 = time.time()
    obs = score(fit_all(zm, sets, "MIMIC-IV"), fit_all(ze, sets, "eICU-CRD"))
    print("observed:", {k: round(v, 3) for k, v in obs.items()}, f"({time.time() - t0:.0f} s per replicate)", flush=True)

    lm, le = strata(M, "MIMIC-IV", by, q), strata(E, "eICU-CRD", by, q)
    rng = np.random.default_rng(seed); reps = []
    for b in range(B):
        pm, pe = permute_within(lm, rng), permute_within(le, rng)
        r = score(fit_all(zm[pm], sets, "MIMIC-IV"), fit_all(ze[pe], sets, "eICU-CRD")); r["rep"] = b; reps.append(r)
        if b % 10 == 0:
            print(b, {k: round(v, 3) for k, v in r.items() if k.endswith("_concordant")}, flush=True)
    R = pd.DataFrame(reps)
    tag = f"null_{pre}{by}{'' if by == 'none' else q}"
    R.to_csv(f"{out}/{tag}_reps.csv", index=False)
    rows = []
    for k, v in obs.items():
        x = R[k]
        rows.append(dict(statistic=k, observed=v, null_mean=x.mean(), null_p2_5=x.quantile(.025), null_p97_5=x.quantile(.975),
                         excess=v - x.mean(), p_one_sided=(1 + (x >= v).sum()) / (len(x) + 1)))
    S = pd.DataFrame(rows); S.to_csv(f"{out}/{tag}_summary.csv", index=False)
    print(S.round(3).to_string(index=False))
    return S


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--data", required=True); ap.add_argument("--out", required=True)
    ap.add_argument("--B", type=int, default=200); ap.add_argument("--strata", type=int, default=10)
    ap.add_argument("--by", default="full", choices=["full", "oasis", "none", "full_hosp"]); ap.add_argument("--cohort", default="all")
    ap.add_argument("--population", default="stroke", choices=["stroke", "sepsis"])
    a = ap.parse_args()
    if a.population == "stroke":
        M, E, _, _ = load_stroke(a.data, a.cohort)
    else:
        import importlib.util
        spec = importlib.util.spec_from_file_location("sepsis02", os.path.join(os.path.dirname(os.path.abspath(__file__)), "02_sepsis_background.py"))
        sep = importlib.util.module_from_spec(spec); spec.loader.exec_module(sep)
        M, E = sep.load_sepsis(a.data)
    run(M.reset_index(drop=True), E.reset_index(drop=True), a.out, a.B, a.strata, a.by, pop=a.population)
