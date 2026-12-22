"""Simulation: cross-database concordance produced by shared confounding alone.

Two databases share one latent illness severity S. Fourteen analytes load on S (loadings shared
between databases up to small differences); the 105 measures are the 14 analytes and their 91 pairwise
differences (log ratios of log-normal analytes). Death depends on S only, so no measure has any effect
beyond severity. Models mirror the paper: S1 adjusts for nothing related to severity, S3 for a noisy
bedside proxy of S, S4 additionally for a better severity score. The replication rule is the paper's
(P<.05 in both databases, same sign). Synthetic data only; no patient data are used.

Outputs: simulation_reps.csv (one row per replicate, database size and step) and
         simulation_summary.csv (mean and 2.5th/97.5th percentiles).

Usage: python 08_simulation.py --out <results>/null [--reps 20] [--direct 0]
--direct gamma gives analytes 1 and 2 a true log odds ratio gamma per SD beyond severity (default 0).
"""
import argparse, itertools, os
import numpy as np, pandas as pd
from scipy import stats

K = 14
PAIRS = [(i, None) for i in range(K)] + list(itertools.combinations(range(K), 2))


def logit_fit(X, y, maxit=30, tol=1e-8):
    b = np.zeros(X.shape[1])
    for _ in range(maxit):
        p = 1 / (1 + np.exp(-(X @ b))); H = X.T @ (X * (p * (1 - p))[:, None])
        step = np.linalg.solve(H, X.T @ (y - p)); b += step
        if np.max(np.abs(step)) < tol:
            break
    p = 1 / (1 + np.exp(-(X @ b)))
    V = np.linalg.inv(X.T @ (X * (p * (1 - p))[:, None]))
    return b, np.sqrt(np.diag(V))


def one_database(n, load, rng, beta, alpha, rel3, rel4, direct):
    S = rng.standard_normal(n)
    L = S[:, None] * load + rng.standard_normal((n, K)) * np.sqrt(1 - load ** 2)
    eta = alpha + beta * S + direct * (L[:, 0] + L[:, 1])
    y = (rng.random(n) < 1 / (1 + np.exp(-eta))).astype(float)
    P3 = np.sqrt(rel3) * S + np.sqrt(1 - rel3) * rng.standard_normal(n)
    P4 = np.sqrt(rel4) * S + np.sqrt(1 - rel4) * rng.standard_normal(n)
    Z = np.column_stack([L[:, i] if j is None else L[:, i] - L[:, j] for i, j in PAIRS])
    Z = (Z - Z.mean(0)) / Z.std(0)
    out = {}
    one = np.ones(n)
    for st, C in [("S1", []), ("S3", [P3]), ("S4", [P3, P4])]:
        b = np.empty(len(PAIRS)); p = np.empty(len(PAIRS))
        for m in range(len(PAIRS)):
            X = np.column_stack([one, Z[:, m]] + C)
            bb, se = logit_fit(X, y)
            b[m], p[m] = bb[1], 2 * stats.norm.sf(abs(bb[1] / se[1]))
        out[st] = (b, p)
    return out, y.mean()


def run(out, reps=20, sizes=(1000, 2500, 5000, 10000, 20000), beta=1.5, alpha=-2.2, rel3=0.5, rel4=0.8,
        load_range=0.6, db_shift=0.1, direct=0.0, seed=20261219):
    os.makedirs(out, exist_ok=True)
    rng = np.random.default_rng(seed); rows = []
    analyte = np.array([j is None for _, j in PAIRS])
    for r in range(reps):
        loadA = rng.uniform(-load_range, load_range, K)                  # analyte-severity structure, new each replicate
        loadB = np.clip(loadA + rng.normal(0, db_shift, K), -0.95, 0.95)  # the second database differs slightly
        for n in sizes:
            fa, mort = one_database(n, loadA, rng, beta, alpha, rel3, rel4, direct)
            fb, _ = one_database(n, loadB, rng, beta, alpha, rel3, rel4, direct)
            for st in ("S1", "S3", "S4"):
                (b1, p1), (b2, p2) = fa[st], fb[st]
                same = np.sign(b1) == np.sign(b2); conc = (p1 < .05) & (p2 < .05) & same
                rows.append(dict(rep=r, n_per_db=n, step=st, mortality=mort, concordant=conc.mean(),
                                 concordant_analytes14=int(conc[analyte].sum()), same_direction=same.mean(),
                                 median_OR_abs=float(np.median(np.exp(np.abs(b1))))))
        print("replicate", r, "done", flush=True)
    R = pd.DataFrame(rows); R.to_csv(os.path.join(out, "simulation_reps.csv"), index=False)
    S = (R.groupby(["n_per_db", "step"])[["mortality", "concordant", "concordant_analytes14", "same_direction", "median_OR_abs"]]
         .agg(["mean", lambda x: x.quantile(.025), lambda x: x.quantile(.975)]))
    S.columns = [f"{a}_{'mean' if b == 'mean' else ('p2_5' if b == '<lambda_0>' else 'p97_5')}" for a, b in S.columns]
    S = S.reset_index(); S.to_csv(os.path.join(out, "simulation_summary.csv"), index=False)
    print(S[["n_per_db", "step", "mortality_mean", "concordant_mean", "concordant_p2_5", "concordant_p97_5", "same_direction_mean"]]
          .round(3).to_string(index=False))
    return S


if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("--out", required=True)
    ap.add_argument("--reps", type=int, default=20); ap.add_argument("--direct", type=float, default=0.0)
    a = ap.parse_args()
    run(a.out, a.reps, direct=a.direct)
