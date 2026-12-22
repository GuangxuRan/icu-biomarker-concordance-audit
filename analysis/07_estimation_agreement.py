"""Estimation-based agreement between databases for the background measures.

Uses only the aggregate model results (background_<tag>_105.csv from 01_stroke_audit.py or
02_sepsis_background.py), so it can run anywhere. For each adjustment step it reports, across measures:
  - Pearson correlation and Lin's concordance correlation coefficient (CCC) of the log odds ratios
    in MIMIC-IV and eICU-CRD;
  - median absolute between-database difference in log odds ratio;
  - per-measure heterogeneity: Cochran Q = (b1 - b2)^2 / (se1^2 + se2^2) on 1 df, I^2 = max(0, (Q - 1) / Q);
    share of measures with heterogeneity P < .05 and median I^2;
  - share with the same direction, and the significance-based concordance used in the paper.
Each statistic is given for all 105 measures and for the 14 analytes alone.

When the file has no se column (sepsis output), se is recovered from b and the two-sided P.

Usage:
  python 07_estimation_agreement.py --bg <results>/primary/background_stroke_105.csv --out <results>/null --tag stroke
  python 07_estimation_agreement.py --bg <results>/sepsis/background_sepsis_105.csv --out <results>/null --tag sepsis
"""
import argparse, os
import numpy as np, pandas as pd
from scipy import stats

ORDER = ["S1", "S1_icu", "S2", "S3", "S4_labfree_OASIS", "S4_labfree_crossfit", "S4_full"]


def ccc(x, y):
    mx, my = x.mean(), y.mean()
    return 2 * np.cov(x, y, ddof=0)[0, 1] / (x.var() + y.var() + (mx - my) ** 2)


def agreement(F):
    F = F.copy()
    if "se" not in F:
        z = stats.norm.isf(F.p.clip(1e-300, 1) / 2)
        F["se"] = np.where(z > 0, F.b.abs() / z, np.nan)
    W = F.pivot_table(index="measure", columns=["db", "step"], values=["b", "se", "p"])
    rows = []
    for st in [s for s in ORDER if ("b", "MIMIC-IV", s) in W.columns]:
        b1, b2 = W[("b", "MIMIC-IV", st)], W[("b", "eICU-CRD", st)]
        s1, s2 = W[("se", "MIMIC-IV", st)], W[("se", "eICU-CRD", st)]
        p1, p2 = W[("p", "MIMIC-IV", st)], W[("p", "eICU-CRD", st)]
        Q = (b1 - b2) ** 2 / (s1 ** 2 + s2 ** 2)
        I2 = ((Q - 1) / Q).clip(lower=0)
        phet = stats.chi2.sf(Q, 1)
        same = np.sign(b1) == np.sign(b2)
        conc = (p1 < .05) & (p2 < .05) & same
        for subset, m in [("all105", np.ones(len(W), bool)), ("analytes14", ~W.index.str.contains("/"))]:
            ok = m & b1.notna() & b2.notna()
            rows.append(dict(step=st, measures=subset, n=int(ok.sum()),
                             pearson_r=np.corrcoef(b1[ok], b2[ok])[0, 1], ccc=ccc(b1[ok].values, b2[ok].values),
                             median_abs_diff_logOR=(b1 - b2)[ok].abs().median(),
                             share_het_p_lt_05=(phet[ok] < .05).mean(), median_I2=I2[ok].median(),
                             share_same_direction=same[ok].mean(), share_concordant_p05=conc[ok].mean()))
    return pd.DataFrame(rows)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--bg", required=True); ap.add_argument("--out", required=True); ap.add_argument("--tag", required=True)
    a = ap.parse_args(); os.makedirs(a.out, exist_ok=True)
    S = agreement(pd.read_csv(a.bg))
    S.to_csv(os.path.join(a.out, f"agreement_{a.tag}.csv"), index=False)
    print(S.round(3).to_string(index=False))
