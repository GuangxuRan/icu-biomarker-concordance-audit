"""
HRR V25 — laboratory-free severity for the over-adjustment check.

1. eicu_oasis(): OASIS (Johnson 2013; cut points as in mimic-code
   mimic-iv/concepts/score/oasis.sql) rebuilt from eICU apacheApsVar.
   apacheApsVar stores one APACHE "worst" day-1 value per variable, so that
   value is used as both the minimum and the maximum in the OASIS rules.
   A missing physiological component scores 0, as in mimic-code. GCS is NULL
   when APACHE recorded it as not assessable because of sedation (meds = 1).
   Elective surgery: apachePredVar records electivesurgery only for operative
   admissions (empty for non-operative ones), so 0 points are given only when
   elective surgery is recorded and 6 points otherwise, as OASIS scores every
   admission that is not elective surgery.
2. crossfit_labfree(): an out-of-fold logit of death from non-laboratory
   physiology only (spline terms), folds by hospital in eICU, by patient in
   MIMIC. It never sees the audited marker, so it cannot absorb it.
"""
import numpy as np, pandas as pd


def _age(a):
    return np.select([a < 24, a <= 53, a <= 77, a <= 89, a >= 90], [0, 3, 6, 9, 7], 0)


def _preicu(m):
    return np.select([m < 10.2, m < 297, m < 1440, m < 18708, m >= 18708], [5, 3, 0, 2, 1], 0)


def _gcs(g):
    return np.select([g <= 7, g < 14, g == 14], [10, 4, 3], 0)


def _hr(lo, hi):
    return np.select([hi > 125, lo < 33, (hi >= 107) & (hi <= 125), (hi >= 89) & (hi <= 106)], [6, 4, 3, 1], 0)


def _map(lo, hi):
    return np.select([lo < 20.65, lo < 51, hi > 143.44, (lo >= 51) & (lo < 61.33)], [4, 3, 3, 2], 0)


def _rr(lo, hi):
    return np.select([lo < 6, hi > 44, hi > 30, hi > 22, lo < 13], [10, 9, 6, 1, 1], 0)


def _temp(lo, hi):
    return np.select([hi > 39.88,
                      (lo >= 33.22) & (lo <= 35.93), (hi >= 33.22) & (hi <= 35.93),
                      lo < 33.22,
                      (lo > 35.93) & (lo <= 36.39), (hi >= 36.89) & (hi <= 39.88)],
                     [6, 4, 4, 3, 2, 2], 0)


def _urine(u):
    return np.select([u < 671.09, u > 6896.80, (u >= 671.09) & (u <= 1426.99), (u >= 1427.00) & (u <= 2544.14)],
                     [10, 8, 5, 1], 0)


def eicu_oasis(d):
    """d: V22.1 eICU rows merged with the eICU_V25 export (age in years)."""
    f = lambda c: pd.to_numeric(d[c], errors="coerce")
    gcs = (f("aps_gcs_eyes") + f("aps_gcs_motor") + f("aps_gcs_verbal")).where(f("aps_gcs_unable_meds") != 1)
    hr, mbp, rr, t = f("aps_heart_rate"), f("aps_mean_bp"), f("aps_resp_rate"), f("aps_temperature_c")
    vent = ((f("aps_vent") == 1) | (f("aps_intubated") == 1) | (f("apv_vent_day1") == 1)).astype(int)
    comp = pd.DataFrame({
        "age_score": _age(f("age")),
        "preiculos_score": _preicu(f("preicu_los_minutes")),
        "gcs_score": _gcs(gcs),
        "heart_rate_score": _hr(hr, hr),
        "meanbp_score": _map(mbp, mbp),
        "resp_rate_score": _rr(rr, rr),
        "temp_score": _temp(t, t),
        "urineoutput_score": _urine(f("aps_urine_ml_24h")),
        "mechvent_score": 9 * vent,
        "electivesurgery_score": np.where(f("apv_elective_surgery") == 1, 0, 6),
    }, index=d.index)
    out = comp.copy()
    out["eicu_oasis"] = comp.sum(axis=1)
    out["eicu_oasis_prob"] = 1 / (1 + np.exp(-(-6.1746 + 0.1275 * out["eicu_oasis"])))
    out["aps_gcs_total"] = gcs
    return out


class _WinsorMedian:
    """Winsorise at the training 1st/99th percentiles and impute the training median (fitted per fold)."""
    def fit(self, X, y=None):
        X = np.asarray(X, float)
        self.lo_, self.hi_ = np.nanpercentile(X, 1, axis=0), np.nanpercentile(X, 99, axis=0)
        self.med_ = np.nanmedian(np.clip(X, self.lo_, self.hi_), axis=0); return self
    def transform(self, X):
        X = np.clip(np.asarray(X, float), self.lo_, self.hi_)
        return np.where(np.isnan(X), self.med_, X)
    def fit_transform(self, X, y=None):
        return self.fit(X).transform(X)
    def get_params(self, deep=True):
        return {}
    def set_params(self, **k):
        return self


def crossfit_labfree(d, y, cols, groups, k=10, seed=20261207):
    """Out-of-fold logit of death from non-laboratory variables only.
    Continuous inputs: winsorised at the 1st/99th percentiles and median-imputed, both fitted within the
    training folds, with a missing indicator; cubic B-splines (5 quantile knots). Binary inputs: missing = 0.
    L2-penalised logistic regression (C = 1). Folds are formed by `groups` (hospital in eICU, patient in
    MIMIC). The score never sees a laboratory value or the audited marker."""
    from sklearn.preprocessing import SplineTransformer, StandardScaler
    from sklearn.linear_model import LogisticRegression
    from sklearn.pipeline import make_pipeline
    from sklearn.compose import ColumnTransformer
    from sklearn.impute import MissingIndicator, SimpleImputer
    X = d[cols].apply(pd.to_numeric, errors="coerce").copy()
    cont = [c for c in cols if X[c].dropna().nunique() > 2]; binv = [c for c in cols if c not in cont]
    ct = ColumnTransformer([("s", make_pipeline(_WinsorMedian(), StandardScaler(), SplineTransformer(n_knots=5, degree=3, knots="quantile")), cont),
                            ("m", MissingIndicator(features="all"), cont),
                            ("b", SimpleImputer(strategy="constant", fill_value=0), binv)])
    g = pd.factorize(groups)[0]
    fold = np.random.default_rng(seed).permutation(g.max() + 1)[g] % k
    lp = np.full(len(X), np.nan); yv = np.asarray(y)
    for f in range(k):
        tr, te = fold != f, fold == f
        mdl = make_pipeline(ct, LogisticRegression(C=1.0, max_iter=2000))
        mdl.fit(X[tr], yv[tr])
        lp[te] = mdl.decision_function(X[te])
    return pd.Series(lp, index=d.index, name="labfree_crossfit_logit")
