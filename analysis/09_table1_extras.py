"""Two aggregate additions for the Critical Care submission (no patient-level output).

1. COPD row for Table 1: n (%) in the five cohort columns.
2. eICU-CRD unit types (patient.unittype) of the included index stays, stroke and sepsis.

Usage (from the analysis folder, same data folder as the other scripts):
  python 09_table1_extras.py --data .. --out ../results_extras
"""
import sys, os, argparse, importlib.util
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import pandas as pd
from common import load_stroke

ap = argparse.ArgumentParser()
ap.add_argument("--data", required=True)
ap.add_argument("--out", required=True)
a = ap.parse_args()
os.makedirs(a.out, exist_ok=True)

M, E, _, _ = load_stroke(a.data, "all")
spec = importlib.util.spec_from_file_location("sepsis02", os.path.join(os.path.dirname(os.path.abspath(__file__)), "02_sepsis_background.py"))
sep = importlib.util.module_from_spec(spec); spec.loader.exec_module(sep)
SM, SE = sep.load_sepsis(a.data)

p = lambda s: f"{int(s.sum()):,} ({100 * s.mean():.1f})"
cols = {"Stroke, MIMIC-IV ICU-level": M[M.icu_level_first_unit_flag == 1],
        "Stroke, MIMIC-IV step-down": M[M.icu_level_first_unit_flag != 1],
        "Stroke, eICU-CRD": E, "Sepsis, MIMIC-IV": SM, "Sepsis, eICU-CRD": SE}
copd = pd.DataFrame({k: {"n": f"{len(d):,}", "COPD": p(d.copd == 1), "COPD missing": int(d.copd.isna().sum())} for k, d in cols.items()})
copd.to_csv(os.path.join(a.out, "table1_copd.csv"))
print(copd.to_string(), "\n")

rows = []
for name, d in [("Stroke", E), ("Sepsis", SE)]:
    vc = d.unittype.fillna("(missing)").value_counts()
    for unit, n in vc.items():
        rows.append(dict(cohort=name, unittype=unit, n=int(n), pct=round(100 * n / len(d), 1)))
U = pd.DataFrame(rows)
U.to_csv(os.path.join(a.out, "eicu_unittype_counts.csv"), index=False)
print(U.to_string(index=False))
