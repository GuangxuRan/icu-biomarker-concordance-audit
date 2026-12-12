"""Run the whole analysis locally, in the order used for the paper.

Usage (from this folder):
    python run_all.py --data <folder with the 10 input CSVs> --out <new results folder>

Writes <out>/primary, <out>/hrr, <out>/sepsis, <out>/figures and one log per step
in <out>/logs. Stops at the first step that fails.
"""
import argparse, os, subprocess, sys, time

HERE = os.path.dirname(os.path.abspath(__file__))
NEEDED = ["stroke_mimic_base.csv", "stroke_eicu_base.csv", "stroke_mimic_units_scores.csv",
          "stroke_eicu_units_apache.csv", "stroke_mimic_labs.csv", "stroke_eicu_labs.csv",
          "stroke_mimic_oasis.csv", "stroke_eicu_labfree.csv", "sepsis_mimic.csv", "sepsis_eicu.csv"]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--data", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    data, out = os.path.abspath(a.data), os.path.abspath(a.out)

    missing = [f for f in NEEDED if not os.path.isfile(os.path.join(data, f))]
    if missing:
        sys.exit("Missing input files in %s:\n  %s" % (data, "\n  ".join(missing)))
    for sub in ("primary", "hrr", "sepsis", "figures", "logs"):
        os.makedirs(os.path.join(out, sub), exist_ok=True)

    P, H, S = (os.path.join(out, s) for s in ("primary", "hrr", "sepsis"))
    steps = [
        ("01_all", ["01_stroke_audit.py", "--data", data, "--out", P, "--cohort", "all"]),
        ("01_hrr", ["01_stroke_audit.py", "--data", data, "--out", H, "--cohort", "hrr"]),
        ("03", ["03_paper_reproduction.py", "--data", data, "--out", P]),
        ("02", ["02_sepsis_background.py", "--data", data, "--out", S,
                "--stroke_bg", os.path.join(P, "background_stroke_105.csv")]),
        ("04", ["04_background_bootstrap.py", "--data", data, "--out", P]),
        ("05", ["05_figures.py", "--res", out, "--out", os.path.join(out, "figures")]),
    ]
    env = dict(os.environ, PYTHONIOENCODING="utf-8", PYTHONHASHSEED="0")
    for tag, cmd in steps:
        t0 = time.time()
        print("[%s] running %s ..." % (tag, cmd[0]), flush=True)
        with open(os.path.join(out, "logs", tag + ".log"), "w", encoding="utf-8") as log:
            r = subprocess.run([sys.executable] + cmd, cwd=HERE, env=env, stdout=log, stderr=subprocess.STDOUT)
        print("[%s] %s in %.1f min" % (tag, "done" if r.returncode == 0 else "FAILED", (time.time() - t0) / 60), flush=True)
        if r.returncode != 0:
            sys.exit("Step %s failed; see %s" % (tag, os.path.join(out, "logs", tag + ".log")))
    print("All steps finished. Next: python compare_results.py --ref ..\\results --new \"%s\"" % out)


if __name__ == "__main__":
    main()
