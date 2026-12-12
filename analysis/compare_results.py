"""Compare a local rerun with the aggregate results reported in the paper.

Usage (from this folder):
    python compare_results.py --ref ..\\results --new <results folder written by run_all.py>

For every CSV in <ref>/primary, <ref>/hrr and <ref>/sepsis it reports whether the
local file exists, has the same rows and columns, and the largest difference in
any number. It then prints the headline numbers quoted in the abstract side by
side. Writes the full comparison to <new>/comparison.csv.
"""
import argparse, os
import numpy as np, pandas as pd


def compare(ref_f, new_f):
    a, b = pd.read_csv(ref_f), pd.read_csv(new_f)
    if a.shape != b.shape or list(a.columns) != list(b.columns):
        return "DIFFERENT SHAPE", np.nan, "ref %s vs new %s" % (a.shape, b.shape)
    num = a.select_dtypes("number").columns
    txt = [c for c in a.columns if c not in num]
    if txt and not a[txt].astype(str).equals(b[txt].astype(str)):
        return "TEXT DIFFERS", np.nan, ""
    if len(num) == 0:
        return "IDENTICAL", 0.0, ""
    x, y = a[num].to_numpy(float), b[num].to_numpy(float)
    nan_mismatch = (np.isnan(x) != np.isnan(y)).sum()
    d = np.abs(x - y)[~(np.isnan(x) | np.isnan(y))]
    rel = d / np.maximum(np.abs(x[~(np.isnan(x) | np.isnan(y))]), 1e-12)
    mx = float(rel.max()) if rel.size else 0.0
    if nan_mismatch:
        return "MISSING VALUES DIFFER", mx, "%d cells" % nan_mismatch
    if mx < 1e-8:
        return "IDENTICAL", mx, ""
    if mx < 1e-4:
        return "SAME (rounding)", mx, ""
    return "CHECK", mx, ""


def headline(R):
    rows = []
    try:
        s = pd.read_csv(os.path.join(R, "primary", "background_stroke_bootstrap_summary.csv"), index_col=0)
        for k, lab in [("S1", "Stroke S1 concordant %"), ("S3", "Stroke S3 concordant %"), ("S4_full", "Stroke S4 full concordant %")]:
            rows.append((lab, 100 * s.loc[k, "point"]))
        rows.append(("Stroke S4 full 95% lower", 100 * s.loc["S4_full", "p2.5"]))
        rows.append(("Stroke S4 full 95% upper", 100 * s.loc["S4_full", "p97.5"]))
    except Exception as e:
        rows.append(("stroke bootstrap summary", str(e)))
    try:
        m = pd.read_csv(os.path.join(R, "sepsis", "background_sepsis_sizematched_summary.csv"), index_col=0)
        for k, lab in [("S1", "Sepsis matched S1 %"), ("S3", "Sepsis matched S3 %"), ("S4_full", "Sepsis matched S4 full %")]:
            rows.append((lab, 100 * m.loc[k, "mean"]))
    except Exception as e:
        rows.append(("sepsis matched summary", str(e)))
    try:
        L = pd.read_csv(os.path.join(R, "primary", "T2_marker_ladder.csv"))
        for mk, db, st in [("HRR", "MIMIC-IV", "S1"), ("HRR", "MIMIC-IV", "S4_full"), ("Glucose", "MIMIC-IV", "S4_full"), ("Glucose", "eICU-CRD", "S4_full")]:
            r = L[(L.marker == mk) & (L.db == db) & (L.step == st)]
            rows.append(("%s %s %s OR per SD" % (mk, db, st), float(r.OR.iloc[0]) if len(r) else "not found"))
    except Exception as e:
        rows.append(("marker ladder", str(e)))
    return rows


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--ref", required=True)
    ap.add_argument("--new", required=True)
    a = ap.parse_args()
    out = []
    for sub in ("primary", "hrr", "sepsis"):
        rd = os.path.join(a.ref, sub)
        for f in sorted(os.listdir(rd)):
            if not f.endswith(".csv"):
                continue
            nf = os.path.join(a.new, sub, f)
            if not os.path.isfile(nf):
                out.append((sub, f, "MISSING IN RERUN", np.nan, ""))
                continue
            out.append((sub, f) + compare(os.path.join(rd, f), nf))
    T = pd.DataFrame(out, columns=["folder", "file", "status", "max_relative_diff", "note"])
    T.to_csv(os.path.join(a.new, "comparison.csv"), index=False)
    pd.set_option("display.width", 200)
    print(T.to_string(index=False))
    print("\nHeadline numbers (paper vs rerun):")
    for (lab, v1), (_, v2) in zip(headline(a.ref), headline(a.new)):
        f = lambda v: "%.3f" % v if isinstance(v, float) else str(v)
        print("  %-36s %10s %10s" % (lab, f(v1), f(v2)))
    bad = T[~T.status.isin(["IDENTICAL", "SAME (rounding)"])]
    print("\n%d of %d files identical or equal to rounding." % (len(T) - len(bad), len(T)))
    if len(bad):
        print("Look at: " + ", ".join(bad.folder + "/" + bad.file))


if __name__ == "__main__":
    main()
