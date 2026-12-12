"""Stability of the background replication rate in stroke: cluster bootstrap (patients in MIMIC-IV,
hospitals in eICU-CRD), refitting all 105 measures at the published-style step, after laboratory-free
OASIS and after the full severity score, with the same replication rule. Measures are kept together in
each resample, so the dependence between measures that share an analyte is preserved.

Usage: python 04_background_bootstrap.py --data ../../data --out ../../results [--B 200]
"""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import argparse, itertools
import numpy as np, pandas as pd
from scipy import stats
from common import *

SEV = {"MIMIC-IV": ("sapsii", "oasis", None), "eICU-CRD": ("apache_iva_aps", "eicu_oasis", "hospital_id")}
STEPS = ["S1", "S3", "S4_labfree_OASIS", "S4_full"]


def prepare(M, E):
    """For each measure x database x step: design matrix, outcome and cluster id of every row."""
    jobs = []
    for x, y_ in [(s, None) for s in A14] + list(itertools.combinations(A14, 2)):
        zm, ze = log_ratio_z(M, E, x, y_)
        name = x.replace("_6h", "") + ("/" + y_.replace("_6h", "") if y_ else "")
        for db, D0, z in [("MIMIC-IV", M, zm), ("eICU-CRD", E, ze)]:
            full, oas, cl = SEV[db]
            D = D0.assign(z=z)
            Di = D[D.icu_level_first_unit_flag == 1] if db == "MIMIC-IV" else D
            d4 = Di.dropna(subset=["z"] + COVL + NONLAB + [full, oas])
            for st, d, cols in [("S1", D.dropna(subset=["z"] + COVL), COVL), ("S3", d4, COVL + NONLAB), ("S4_labfree_OASIS", d4, COVL + NONLAB + [oas]),
                                ("S4_full", d4, COVL + NONLAB + [full])]:
                X, _ = design(d, ["z"] + cols)
                key = d[cl] if cl else d.patient_id
                ref = E.hospital_id.unique() if cl else M.patient_id.unique()
                cid = pd.Index(ref).get_indexer(key)
                jobs.append((name, db, st, X, d.y.values.astype(float), cid))
    return jobs


def rates(jobs, counts=None):
    """counts: dict db -> number of times each patient (MIMIC-IV) / hospital (eICU-CRD) was drawn."""
    out = {}
    for name, db, st, X, y, cid in jobs:
        w = None if counts is None else counts[db][cid]
        g = cid if db == "eICU-CRD" else None
        try:
            b, se = fast_logit(X, y, g, w)
            out[(name, db, st)] = (b[1], 2 * stats.norm.sf(abs(b[1] / se[1])))
        except np.linalg.LinAlgError:
            out[(name, db, st)] = (np.nan, np.nan)
    res = {}
    names = sorted({k[0] for k in out})
    for st in STEPS:
        ok = [out[(n, "MIMIC-IV", st)][1] < .05 and out[(n, "eICU-CRD", st)][1] < .05 and
              np.sign(out[(n, "MIMIC-IV", st)][0]) == np.sign(out[(n, "eICU-CRD", st)][0]) for n in names]
        res[st] = float(np.mean(ok))
    return res


if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("--data", required=True); ap.add_argument("--out", required=True)
    ap.add_argument("--B", type=int, default=200); ap.add_argument("--cohort", default="all")
    a = ap.parse_args(); os.makedirs(a.out, exist_ok=True)
    M, E, _, _ = load_stroke(a.data, a.cohort)
    jobs = prepare(M, E)
    point = rates(jobs); print("point:", {k: round(v, 3) for k, v in point.items()}, flush=True)
    rng = np.random.default_rng(20261209); R = []
    npat, nhos = M.patient_id.nunique(), E.hospital_id.nunique()
    for b in range(a.B):
        cnt = {"MIMIC-IV": np.bincount(rng.integers(0, npat, npat), minlength=npat).astype(float),
               "eICU-CRD": np.bincount(rng.integers(0, nhos, nhos), minlength=nhos).astype(float)}
        r = rates(jobs, cnt); r["rep"] = b; R.append(r)
        if b % 20 == 0: print(b, {k: round(v, 3) for k, v in r.items() if k != "rep"}, flush=True)
    R = pd.DataFrame(R); R["diff_S1_minus_full"] = R.S1 - R.S4_full; R.to_csv(f"{a.out}/background_stroke_bootstrap_reps.csv", index=False)
    S = pd.DataFrame({"point": {**point, "diff_S1_minus_full": point["S1"] - point["S4_full"]},
                      "p2.5": R.drop(columns="rep").quantile(.025), "p97.5": R.drop(columns="rep").quantile(.975)})
    S.to_csv(f"{a.out}/background_stroke_bootstrap_summary.csv"); print(S.round(3))
