"""Figures 1-5 and the graphical abstract from the result CSVs (PDF, EPS and 1000-dpi LZW TIFF).

Usage: python 05_figures.py --res <results folder> --out <figure folder>
<results folder> holds primary/, hrr/ and sepsis/ as written by scripts 01-04.
"""
import argparse, os
import numpy as np, pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.transforms as mtrans
from matplotlib.lines import Line2D
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch
from PIL import Image

plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Arial", "Liberation Sans", "DejaVu Sans"], "font.size": 7.5,
                     "axes.titlesize": 8.5, "axes.labelsize": 7.5, "xtick.labelsize": 7, "ytick.labelsize": 7, "legend.fontsize": 7,
                     "axes.spines.top": False, "axes.spines.right": False, "axes.linewidth": 0.6, "xtick.major.width": 0.6,
                     "ytick.major.width": 0.6, "axes.titlelocation": "left", "legend.frameon": False, "pdf.fonttype": 42, "ps.fonttype": 42,
                     "savefig.bbox": "tight", "savefig.pad_inches": 0.03})
C = dict(pub="#9aa5b1", mid="#b9c2cc", lf="#6fa8dc", cf="#9cc3e6", full="#08519c", stroke="#1f5f99", sepsis="#d55e00",
         ink="#222222", grey="#c9ced4", band="#f3f4f6", num="#2f4b7c", den="#b5651d")


def letter(ax, s, dx=-0.12, dy=1.03):
    ax.text(dx, dy, s, transform=ax.transAxes, fontsize=9.5, fontweight="bold", va="bottom", ha="left")


def save(fig, out, name):
    for ext in ("pdf", "eps"):
        fig.savefig(os.path.join(out, f"{name}.{ext}"))
    tmp = os.path.join(out, f"{name}.tmp.png"); fig.savefig(tmp, dpi=1000)
    im = Image.open(tmp).convert("RGB"); im.save(os.path.join(out, f"{name}.tiff"), compression="tiff_lzw", dpi=(1000, 1000)); os.remove(tmp)
    plt.close(fig)


def logx(ax, lo, hi, ticks):
    ax.set_xscale("log"); ax.set_xlim(lo, hi); ax.minorticks_off(); ax.set_xticks(ticks); ax.set_xticklabels([f"{t:g}" for t in ticks])


# ------------------------------------------------------------------------------------------------ Figure 1
def fig1(R, out):
    fl = pd.read_csv(f"{R}/primary/stroke_flow.csv").set_index(["db", "step"])
    sc = pd.read_csv(f"{R}/sepsis/sepsis_cohorts.csv", index_col=0)
    g = lambda db, st: fl.loc[(db, st)]
    fig = plt.figure(figsize=(7.05, 4.1)); ax = fig.add_axes([0, 0, 1, 1]); ax.axis("off"); ax.set_xlim(0, 72); ax.set_ylim(0, 41)
    def box(x, y, w, h, fc, ec, lw=0.7):
        ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0,rounding_size=0.6", fc=fc, ec=ec, lw=lw))
    def arrow(x0, y0, x1, y1):
        ax.add_patch(FancyArrowPatch((x0, y0), (x1, y1), arrowstyle="-|>", mutation_scale=7, lw=0.8, color="#555555"))
    def tx(x, y, s, **k):
        d = dict(fontsize=7, va="top", ha="left", color=C["ink"], linespacing=1.3); d.update(k); ax.text(x, y, s, **d)
    for x, t in [(0.6, "Measures"), (20.0, "Cohorts"), (47.0, "Adjustment ladder")]:
        tx(x, 40.2, t, fontsize=8.5)
    items = [("8 published stroke markers", "HRR, RAR, LAR, BAR, RPR,\nGLR, anion gap, glucose"),
             ("105 arbitrary measures", "14 routine analytes and\nall 91 pairwise log ratios;\nstroke and sepsis"),
             ("3 published studies", "Liu 2023, Huang 2026,\nChen 2026: rebuilt in their\nown cohorts, then audited")]
    for (t, s), y0 in zip(items, [27.0, 15.5, 4.0]):
        box(0.6, y0, 16.8, 9.5, "#f4f5f7", "#c9ced4"); tx(1.5, y0 + 8.5, t, fontsize=7.5); tx(1.5, y0 + 6.2, s, color="#444444")
    arrow(17.6, 30.5, 19.5, 30.5); arrow(17.6, 24.9, 19.5, 24.9)
    for j, c in enumerate(["MIMIC-IV v3.1", "eICU-CRD v2.0"]):
        tx(21.6 + j * 12.4, 37.4, c, fontsize=7.5)
    pm, pe = g("MIMIC-IV", "+ outcome known (primary cohort)"), g("eICU-CRD", "+ outcome known (primary cohort)")
    hm, he = g("MIMIC-IV", "+ hemoglobin/RDW pair within ±6 h (HRR-gated sensitivity cohort)"), g("eICU-CRD", "+ hemoglobin/RDW pair within ±6 h (HRR-gated sensitivity cohort)")
    cells = {("Stroke", 0): f"{pm.n:,} patients\n{pm.deaths:,} deaths\nHb/RDW-gated:\n{hm.n:,} ({hm.deaths} deaths)",
             ("Stroke", 1): f"{pe.n:,} patients\n{pe.deaths:,} deaths\nHb/RDW-gated:\n{he.n:,} ({he.deaths} deaths)",
             ("Sepsis", 0): f"{int(sc.loc['MIMIC-IV all','n']):,} patients\n{int(sc.loc['MIMIC-IV all','deaths']):,} deaths\nSepsis-3",
             ("Sepsis", 1): f"{int(sc.loc['eICU-CRD','n']):,} patients\n{int(sc.loc['eICU-CRD','deaths']):,} deaths\n{int(sc.loc['eICU-CRD','hospitals'])} hospitals"}
    for i, (dz, col) in enumerate([("Stroke", C["stroke"]), ("Sepsis", C["sepsis"])]):
        y0 = 25.6 - i * 11.4
        ax.text(20.4, y0 + 4.8, dz, fontsize=7.5, rotation=90, ha="center", va="center", color=col)
        for j in range(2):
            box(21.4 + j * 12.4, y0, 11.6, 9.8, "white", col, lw=0.9); tx(22.2 + j * 12.4, y0 + 8.9, cells[(dz, j)])
    box(21.4, 4.0, 24.0, 9.0, "#f4f5f7", "#c9ced4")
    tx(22.2, 12.2, "Index ICU stay ≤48 h after admission;\noutcome known. Each model uses the\npatients with its values (±6 h of ICU\nadmission). Outcome: in-hospital death.\nSepsis: background measures only.", color="#444444")
    arrow(45.6, 34.3, 46.8, 34.3)
    lad = [(31.4, 5.8, "S1  Published-style model", "age, sex, race, 7 comorbidities;\nall MIMIC-IV units", C["pub"], "white"),
           (25.6, 4.4, "S2  ICU-level units, common sample", "MIMIC-IV step-down units removed", C["mid"], C["ink"]),
           (20.0, 4.4, "S3  + GCS, ventilation, vasopressor", "non-laboratory acuity, first 24 h", "#a8b3c0", C["ink"])]
    for y0, h_, t, s, fc, tc in lad:
        box(47.0, y0, 24.4, h_, fc, fc); tx(47.8, y0 + h_ - 0.7, t, fontsize=7.5, color=tc); tx(47.8, y0 + h_ - 2.6, s, color=tc)
    arrow(59.2, 31.3, 59.2, 30.1); arrow(59.2, 25.5, 59.2, 24.5); arrow(59.2, 19.9, 59.2, 18.6)
    tx(47.8, 18.1, "S4  + first-day severity score, one of:", fontsize=7.5)
    for k, (t, fc, tc) in enumerate([("Laboratory-free OASIS", C["lf"], "white"), ("Cross-fitted laboratory-free score", C["cf"], C["ink"]),
                                    ("Full score: SAPS-II or APACHE IVa APS", C["full"], "white")]):
        y0 = 12.3 - k * 3.6; box(48.4, y0, 23.0, 3.0, fc, fc); ax.text(49.2, y0 + 1.5, t, fontsize=7, va="center", color=tc)
    tx(47.0, 3.4, "Concordant = P < 0.05 in both databases,\nsame direction", color="#555555")
    save(fig, out, "Figure1_design")


# ------------------------------------------------------------------------------------------------ Figure 2
def fig2(R, out):
    BS = pd.read_csv(f"{R}/primary/background_stroke_105.csv")
    SK = pd.read_csv(f"{R}/primary/background_stroke_summary.csv").set_index("step")
    SS = pd.read_csv(f"{R}/sepsis/background_sepsis_summary.csv").set_index("step")
    SM = pd.read_csv(f"{R}/sepsis/background_sepsis_sizematched_summary.csv", index_col=0)
    BB = pd.read_csv(f"{R}/primary/background_stroke_bootstrap_summary.csv", index_col=0)
    def wide(step):
        w = BS[BS.step == step].pivot(index="measure", columns="db", values=["b", "p"])
        rep = (w["p"]["MIMIC-IV"] < .05) & (w["p"]["eICU-CRD"] < .05) & (np.sign(w["b"]["MIMIC-IV"]) == np.sign(w["b"]["eICU-CRD"]))
        return np.exp(w["b"]["MIMIC-IV"]), np.exp(w["b"]["eICU-CRD"]), rep
    fig = plt.figure(figsize=(7.0, 5.8)); gs = fig.add_gridspec(2, 2, wspace=0.42, hspace=0.5)
    ax1, ax2 = fig.add_subplot(gs[0, 0]), fig.add_subplot(gs[0, 1])
    for ax, st, ttl, lt in [(ax1, "S1", "Published-style model", "a"), (ax2, "S4_full", "Full severity adjustment", "b")]:
        xm, xe, rep = wide(st)
        ax.plot([0.4, 2.8], [0.4, 2.8], color="#999999", lw=0.6, ls=(0, (3, 2)), zorder=1)
        ax.axhline(1, color="#cccccc", lw=0.5, zorder=0); ax.axvline(1, color="#cccccc", lw=0.5, zorder=0)
        ax.scatter(xm[~rep], xe[~rep], s=13, c=C["grey"], edgecolors="white", linewidths=0.3, zorder=2, label="Not concordant")
        ax.scatter(xm[rep], xe[rep], s=13, c=C["stroke"], edgecolors="white", linewidths=0.3, zorder=3, label="Concordant")
        ax.set_xscale("log"); ax.set_yscale("log"); ax.set_xlim(0.4, 2.8); ax.set_ylim(0.4, 2.8); ax.minorticks_off()
        for f in (ax.set_xticks, ax.set_yticks): f([0.5, 1, 2])
        ax.set_xticklabels(["0.5", "1", "2"]); ax.set_yticklabels(["0.5", "1", "2"]); ax.set_aspect("equal")
        ax.set_xlabel("MIMIC-IV odds ratio per SD"); ax.set_ylabel("eICU-CRD odds ratio per SD")
        ax.set_title(f"{ttl}: {int(rep.sum())} of 105 concordant"); letter(ax, lt, dx=-0.3)
    ax1.legend(loc="upper left", handletextpad=0.2, borderaxespad=0.2)
    ax3, ax4 = fig.add_subplot(gs[1, 0]), fig.add_subplot(gs[1, 1])
    steps = ["S1", "S2", "S3", "S4_labfree_OASIS", "S4_labfree_crossfit", "S4_full"]
    xl = ["S1", "S2", "S3", "S4\nOASIS", "S4\ncross-\nfit", "S4\nfull"]
    x = np.arange(len(steps))
    ax3.plot(x, SK.loc[steps, "replicated"] * 100, "-o", color=C["stroke"], ms=4.5, lw=1.2, label="Stroke", zorder=3)
    for st in ["S1", "S3", "S4_labfree_OASIS", "S4_full"]:
        i = steps.index(st)
        ax3.plot([i - 0.12] * 2, [BB.loc[st, "p2.5"] * 100, BB.loc[st, "p97.5"] * 100], color=C["stroke"], lw=1, zorder=2)
        ax3.errorbar(i + 0.14, SM.loc[st, "mean"] * 100, yerr=[[(SM.loc[st, "mean"] - SM.loc[st, "p2.5"]) * 100], [(SM.loc[st, "p97.5"] - SM.loc[st, "mean"]) * 100]],
                     fmt="s", color=C["sepsis"], ms=4.2, elinewidth=1, capsize=0, zorder=3, label="Sepsis, matched samples" if st == "S1" else None)
    ax3.plot(x + 0.14, SS.loc[steps, "replicated"] * 100, ":s", color=C["sepsis"], mfc="white", ms=4, lw=0.9,
             label="Sepsis, full cohorts", zorder=2)
    ax3.set_xticks(x); ax3.set_xticklabels(xl, fontsize=7); ax3.set_ylim(0, 118); ax3.set_yticks(range(0, 101, 20)); ax3.set_xlim(-0.5, 5.6)
    ax3.set_ylabel("Measures concordant (%)"); ax3.set_title("Concordance along the ladder")
    ax3.legend(loc="upper right", handlelength=1.8, borderaxespad=0.1); letter(ax3, "c", dx=-0.3)
    for db, mk, mf in [("MIMIC", "o", None), ("eICU", "s", "white")]:
        ax4.plot(x, SK.loc[steps, f"median_absOR_{db}"], "-" + mk, color=C["stroke"], mfc=mf or C["stroke"], ms=4.5, lw=1.2)
        sx = [i for i, s in enumerate(steps) if s in SS.index]
        ax4.plot(np.array(sx) + 0.1, SS.loc[[steps[i] for i in sx], f"median_absOR_{db}"], "-" + mk, color=C["sepsis"], mfc=mf or C["sepsis"], ms=4.5, lw=1.2)
    ax4.set_xticks(x); ax4.set_xticklabels(xl, fontsize=7); ax4.set_xlim(-0.5, 5.6); ax4.set_ylim(1.0, 1.5)
    ax4.set_ylabel("Median exp(|log OR|) per SD"); ax4.set_title("Effect size of the 105 measures")
    h4 = [Line2D([], [], color=C["stroke"], lw=1.2, label="Stroke"), Line2D([], [], color=C["sepsis"], lw=1.2, label="Sepsis (full cohorts)"),
          Line2D([], [], color="#555555", marker="o", lw=0, ms=4.5, label="MIMIC-IV"), Line2D([], [], color="#555555", marker="s", mfc="white", lw=0, ms=4.5, label="eICU-CRD")]
    ax4.legend(handles=h4, loc="upper right", ncol=2, handlelength=1.5, columnspacing=1.0, borderaxespad=0.1); letter(ax4, "d", dx=-0.3)
    save(fig, out, "Figure2_background_concordance")


# ------------------------------------------------------------------------------------------------ Figure 3
ORDER = ["HRR", "RAR", "LAR", "BAR", "RPR", "GLR", "AnionGap", "Glucose"]
LAB = {"HRR": "Hemoglobin/RDW (HRR)", "RAR": "RDW/albumin (RAR)", "LAR": "Lactate/albumin (LAR)", "BAR": "BUN/albumin (BAR)",
       "RPR": "RDW/platelets (RPR)", "GLR": "Glucose/lymphocytes (GLR)", "AnionGap": "Anion gap", "Glucose": "Glucose"}


def fig3(R, out):
    L = pd.read_csv(f"{R}/primary/T2_marker_ladder.csv")
    steps = [("S1", "S1 published-style model", C["pub"], "o"), ("S4_labfree_OASIS", "S4 + laboratory-free OASIS", C["lf"], "s"), ("S4_full", "S4 + full severity score", C["full"], "D")]
    fig, axes = plt.subplots(1, 2, figsize=(6.85, 3.75), sharey=True, gridspec_kw=dict(wspace=0.06)); fig.subplots_adjust(bottom=0.24)
    for ax, db, lt in zip(axes, ["MIMIC-IV", "eICU-CRD"], "ab"):
        for i, mk in enumerate(ORDER):
            y0 = len(ORDER) - 1 - i
            if i % 2 == 0: ax.axhspan(y0 - 0.5, y0 + 0.5, color=C["band"], lw=0, zorder=0)
            for j, (st, nm, col, m) in enumerate(steps):
                r = L[(L.marker == mk) & (L.db == db) & (L.step == st)].iloc[0]; y = y0 + 0.24 - j * 0.24; sig = r.lo > 1 or r.hi < 1
                ax.plot([r.lo, r.hi], [y, y], color=col, lw=1.1, solid_capstyle="butt", zorder=2)
                ax.plot(r.OR, y, m, ms=4.2, mfc=col if sig else "white", mec=col, mew=0.9, zorder=3)
        ax.axvline(1, color="#555555", lw=0.6, zorder=1); logx(ax, 0.55, 2.75, [0.6, 0.8, 1, 1.25, 1.6, 2, 2.5])
        ax.set_title(db); letter(ax, lt, dx=-0.04 if lt == "b" else -0.47); ax.set_ylim(-0.6, len(ORDER) - 0.4)
    fig.supxlabel("Odds ratio for in-hospital death per SD (log scale)", y=0.125, fontsize=8)
    axes[0].set_yticks(range(len(ORDER))); axes[0].set_yticklabels([LAB[m] for m in ORDER[::-1]]); axes[0].tick_params(axis="y", length=0)
    h = [Line2D([], [], color=c, marker=m, ms=4.2, lw=1.1, label=n) for _, n, c, m in steps]
    h.append(Line2D([], [], color="#555555", marker="o", mfc="white", ms=4.2, lw=0, label="Open: 95% CI includes 1"))
    fig.legend(handles=h, loc="lower center", ncol=2, bbox_to_anchor=(0.5, -0.01), handlelength=1.6, columnspacing=1.5)
    save(fig, out, "Figure3_marker_audit")


# ------------------------------------------------------------------------------------------------ Figure 4
def fig4(R, out):
    RD = pd.read_csv(f"{R}/primary/mech_ratio_decomposition.csv")
    MS = pd.read_csv(f"{R}/primary/mech_measurement_selection.csv"); MSs = pd.read_csv(f"{R}/sepsis/sepsis_measurement_selection.csv")
    L = pd.read_csv(f"{R}/primary/T2_marker_ladder.csv")
    cn = {"hgb_6h": "Hb", "rdw_6h": "RDW", "albumin_6h": "Alb", "lactate_6h": "Lactate", "platelet_6h": "Plt", "glucose_6h": "Glucose", "LYM": "Lymph", "bun_6h": "BUN"}
    fig = plt.figure(figsize=(6.6, 5.1))
    gs = fig.add_gridspec(2, 2, width_ratios=[1.05, 1], height_ratios=[1, 1.1], wspace=0.95, hspace=0.62)
    axa = fig.add_subplot(gs[:, 0]); rat = ["HRR", "RPR", "GLR", "BAR", "RAR", "LAR"]; yt, yl = [], []
    for i, k in enumerate(rat):
        y0 = -i
        if i % 2 == 0: axa.axhspan(y0 - 0.5, y0 + 0.5, color=C["band"], lw=0, zorder=0)
        for j, (db, mk) in enumerate([("MIMIC-IV", "o"), ("eICU-CRD", "s")]):
            r = RD[(RD.marker == k) & (RD.db == db)].iloc[0]; y = y0 + 0.2 - 0.4 * j
            for pre, col, dy in [("num", C["num"], 0.07), ("den", C["den"], -0.07)]:
                axa.plot([r[f"lo_{pre}"], r[f"hi_{pre}"]], [y + dy, y + dy], color=col, lw=1.0, zorder=2)
                axa.plot(r[f"OR_{pre}"], y + dy, mk, ms=4, color=col, mfc=col if db == "MIMIC-IV" else "white", mew=0.9, zorder=3)
            p = r.p_ratio_constraint; axa.text(2.35, y, "<0.001" if p < 0.001 else f"{p:.3f}" if p < 0.01 else f"{p:.2f}", ha="left", va="center", fontsize=7)
        yt.append(y0); yl.append(f"{k}\n{cn[r.numerator]} / {cn[r.denominator]}")
    axa.text(2.35, 0.55, "P, fixed\nratio form", ha="left", va="bottom", fontsize=7, color="#555555")
    axa.axvline(1, color="#555555", lw=0.6); logx(axa, 0.55, 2.3, [0.6, 1, 1.6])
    axa.set_yticks(yt); axa.set_yticklabels(yl); axa.tick_params(axis="y", length=0); axa.set_ylim(-5.6, 1.2)
    axa.set_xlabel("Odds ratio per SD of log component"); axa.set_title("Ratios split into components"); letter(axa, "a", dx=-0.42)
    ha = [Line2D([], [], color=C["num"], lw=1, label="Numerator"), Line2D([], [], color=C["den"], lw=1, label="Denominator"),
          Line2D([], [], color="#555555", marker="o", lw=0, ms=4, label="MIMIC-IV"), Line2D([], [], color="#555555", marker="s", mfc="white", lw=0, ms=4, label="eICU-CRD")]
    axa.legend(handles=ha, loc="upper center", bbox_to_anchor=(0.45, -0.1), ncol=2, handlelength=1.4, columnspacing=1.0)
    axb = fig.add_subplot(gs[0, 1])
    coh = [("MIMIC-IV", MS, C["stroke"], "o", None), ("eICU-CRD", MS, C["stroke"], "s", "white"), ("MIMIC-IV", MSs, C["sepsis"], "o", None), ("eICU-CRD", MSs, C["sepsis"], "s", "white")]
    for i, lab in enumerate(["lactate_6h", "albumin_6h", "lymph_pct_6h"]):
        if i % 2 == 0: axb.axhspan(-i - 0.5, -i + 0.5, color=C["band"], lw=0, zorder=0)
        for j, (db, D, col, mk, mf) in enumerate(coh):
            r = D[(D.db == db) & (D.lab == lab)].iloc[0]; y = -i + 0.3 - 0.2 * j
            axb.plot(r.mort_measured - r.mort_not, y, mk, ms=4.3, color=col, mfc=mf or col, mew=0.9, zorder=3)
    axb.axvline(0, color="#555555", lw=0.6); axb.set_yticks([0, -1, -2]); axb.set_yticklabels(["Lactate", "Albumin", "Differential\ncount"])
    axb.tick_params(axis="y", length=0); axb.set_ylim(-2.55, 0.5); axb.set_xlim(-4, 22); axb.set_xticks([0, 5, 10, 15, 20])
    axb.set_xlabel("Mortality with minus without a value in\nthe window (percentage points)"); axb.set_title("Who has the value recorded"); letter(axb, "b", dx=-0.52)
    hb = [Line2D([], [], color=C["stroke"], marker="o", lw=0, ms=4.3, label="Stroke, MIMIC-IV"), Line2D([], [], color=C["stroke"], marker="s", mfc="white", lw=0, ms=4.3, label="Stroke, eICU-CRD"),
          Line2D([], [], color=C["sepsis"], marker="o", lw=0, ms=4.3, label="Sepsis, MIMIC-IV"), Line2D([], [], color=C["sepsis"], marker="s", mfc="white", lw=0, ms=4.3, label="Sepsis, eICU-CRD")]
    axb.legend(handles=hb, loc="upper left", bbox_to_anchor=(1.0, 1.0), handletextpad=0.2, borderaxespad=0.0)
    axc = fig.add_subplot(gs[1, 1])
    for i, mk in enumerate(ORDER):
        a = L[(L.marker == mk) & (L.db == "MIMIC-IV") & (L.step == "S1")].iloc[0]; b = L[(L.marker == mk) & (L.db == "MIMIC-IV") & (L.step == "S1_icu")].iloc[0]
        y = -i; axc.plot([a.OR, b.OR], [y, y], color=C["grey"], lw=1.6, zorder=1, solid_capstyle="round")
        axc.plot(a.OR, y, "o", ms=4.3, color=C["pub"], zorder=2); axc.plot(b.OR, y, "o", ms=4.3, color=C["stroke"], zorder=3)
    axc.axvline(1, color="#555555", lw=0.6); logx(axc, 0.65, 1.8, [0.7, 1, 1.4])
    axc.set_yticks([-i for i in range(len(ORDER))]); axc.set_yticklabels([LAB[m].split(" (")[0] if m in ("AnionGap", "Glucose") else m for m in ORDER])
    axc.tick_params(axis="y", length=0); axc.set_ylim(-len(ORDER) + 0.4, 0.6)
    axc.set_xlabel("MIMIC-IV odds ratio per SD, S1 covariates"); axc.set_title("Removing step-down units"); letter(axc, "c", dx=-0.52)
    axc.legend(handles=[Line2D([], [], color=C["pub"], marker="o", lw=0, ms=4.3, label="All units"), Line2D([], [], color=C["stroke"], marker="o", lw=0, ms=4.3, label="ICU-level units")],
               loc="upper left", bbox_to_anchor=(1.0, 1.0), handletextpad=0.2, borderaxespad=0.0)
    save(fig, out, "Figure4_mechanisms")


# ------------------------------------------------------------------------------------------------ Figure 5
def fig5(R, out):
    T = pd.read_csv(f"{R}/primary/T3_paper_reproduction.csv")
    row = lambda st, db, key: T[(T.study == st) & (T.db == db) & T.model.str.startswith(key)].iloc[0]
    G = [("Liu et al. 2023 · subarachnoid hemorrhage · MIMIC-IV · Cox", "Liu 2023", "MIMIC-IV", 0.887, [
            ("Model II, approximate reconstruction", "Model II", C["pub"]), ("Restricted to ICU-level units", "Audit: ICU-level units", C["mid"]),
            ("+ laboratory-free OASIS", "Audit: ICU-level + laboratory-free", C["lf"]), ("+ SAPS-II", "Audit: ICU-level + SAPS", C["full"])]),
         ("Huang et al. 2026 · hemorrhagic stroke · MIMIC-IV · Cox", "Huang 2026", "MIMIC-IV", 0.510, [
            ("Model 3, approximate reconstruction", "Model 3", C["pub"]), ("ICU-level units + GCS, ventilation, vasopressor", "Audit: + GCS", C["mid"]),
            ("+ laboratory-free OASIS", "Audit: + laboratory-free", C["lf"]), ("+ SAPS-II", "Audit: + full", C["full"])]),
         ("Huang et al. 2026 · hemorrhagic stroke · eICU-CRD · Cox", "Huang 2026", "eICU-CRD", 0.508, [
            ("Model 3, approximate reconstruction", "Model 3", C["pub"]), ("+ GCS, ventilation, vasopressor", "Audit: + GCS", C["mid"]),
            ("+ laboratory-free OASIS", "Audit: + laboratory-free", C["lf"]), ("+ APACHE IVa APS", "Audit: + full", C["full"])]),
         ("Chen et al. 2026 · all stroke · eICU-CRD · logistic, APACHE-IV in model", "Chen 2026", "eICU-CRD", 1.046, [
            ("Published model, reconstructed", "Adjusted incl", C["pub"]), ("Common sample: APACHE-IV, clustered SE", "Audit (common sample): APACHE-IV", C["mid"]),
            ("Common sample: laboratory-free OASIS", "Audit (common sample): laboratory-free", C["lf"]), ("Common sample: APACHE IVa APS", "Audit (common sample): APACHE IVa", C["full"])])]
    fig, ax = plt.subplots(figsize=(7.2, 5.7)); fig.subplots_adjust(left=0.43, right=0.72, top=0.97, bottom=0.09)
    th = mtrans.blended_transform_factory(fig.transFigure, ax.transData); te = mtrans.blended_transform_factory(ax.transAxes, ax.transData)
    y = 0; yt, yl = [], []
    for title, st, db, pub, rows in G:
        ax.text(0.01, y, title, transform=th, ha="left", va="center", fontsize=8, color=C["ink"]); y -= 1
        sd = T[(T.study == st) & (T.db == db)].SD.dropna().iloc[0]; pv = pub ** sd
        ax.plot(pv, y, marker="*", ms=8, color="black", lw=0, zorder=4); yt.append(y); yl.append("Published estimate")
        ax.text(1.04, y, f"{pv:.2f}", transform=te, va="center", ha="left", fontsize=7)
        for nm, key, col in rows:
            y -= 1; r = row(st, db, key); sig = r.lo_perSD > 1 or r.hi_perSD < 1
            ax.plot([r.lo_perSD, r.hi_perSD], [y, y], color=col, lw=1.3, solid_capstyle="butt", zorder=2)
            ax.plot(r.est_perSD, y, "o", ms=4.5, mfc=col if sig else "white", mec=col, mew=1, zorder=3)
            ax.text(1.04, y, f"{r.est_perSD:.2f} ({r.lo_perSD:.2f}–{r.hi_perSD:.2f})", transform=te, va="center", ha="left", fontsize=7)
            ax.text(1.72, y, f"{int(r.n):,}/{int(r.deaths):,}", transform=te, va="center", ha="right", fontsize=7, color="#555555")
            yt.append(y); yl.append(nm)
        y -= 1.3
    ax.text(1.04, 0, "Per SD (95% CI)", transform=te, ha="left", va="center", fontsize=7, color="#555555")
    ax.text(1.72, 0, "n/deaths", transform=te, ha="right", va="center", fontsize=7, color="#555555")
    ax.axvline(1, color="#555555", lw=0.6); logx(ax, 0.62, 1.55, [0.7, 0.8, 0.9, 1, 1.1, 1.25, 1.4])
    ax.set_yticks(yt); ax.set_yticklabels(yl); ax.tick_params(axis="y", length=0); ax.set_ylim(y + 0.8, 0.6); ax.spines["left"].set_visible(False)
    ax.set_xlabel("Hazard or odds ratio for in-hospital death per SD (log scale)")
    save(fig, out, "Figure5_reproduction")


# ------------------------------------------------------------------------------------------------ Graphical abstract
def graphical(R, out):
    SK = pd.read_csv(f"{R}/primary/background_stroke_summary.csv").set_index("step")
    SM = pd.read_csv(f"{R}/sepsis/background_sepsis_sizematched_summary.csv", index_col=0)
    L = pd.read_csv(f"{R}/primary/T2_marker_ladder.csv")
    fig = plt.figure(figsize=(6.6, 2.64)); a0 = fig.add_axes([0, 0, 1, 1]); a0.axis("off"); a0.set_xlim(0, 66); a0.set_ylim(0, 26.4)
    a0.text(1, 24.6, "How often do laboratory measures agree across MIMIC-IV and eICU-CRD?", fontsize=9.5, va="top", color=C["ink"])
    a0.text(1, 19.6, "105 arbitrary laboratory\nmeasures and ratios", fontsize=8, va="top", color=C["ink"], linespacing=1.3)
    a0.text(1, 13.2, "Stroke and sepsis cohorts;\nsepsis matched to stroke\nin size and deaths", fontsize=7, va="top", color="#444444", linespacing=1.3)
    ax = fig.add_axes([0.37, 0.17, 0.30, 0.62])
    cats = ["Published-style\nmodel", "+ laboratory-free\nseverity", "+ full\nseverity"]
    sv = [SK.loc[s, "replicated"] for s in ["S1", "S4_labfree_OASIS", "S4_full"]]; pv = list(SM.loc[["S1", "S4_labfree_OASIS", "S4_full"], "mean"])
    yy = np.arange(3)[::-1]
    ax.barh(yy + 0.18, np.array(sv) * 100, height=0.34, color=C["stroke"], label="Stroke"); ax.barh(yy - 0.18, np.array(pv) * 100, height=0.34, color=C["sepsis"], label="Sepsis")
    for y_, s_, p_ in zip(yy, sv, pv):
        ax.text(s_ * 100 + 1.5, y_ + 0.18, f"{s_*100:.0f}%", va="center", fontsize=7.5, color=C["stroke"]); ax.text(p_ * 100 + 1.5, y_ - 0.18, f"{p_*100:.0f}%", va="center", fontsize=7.5, color=C["sepsis"])
    ax.set_yticks(yy); ax.set_yticklabels(cats); ax.tick_params(axis="y", length=0); ax.set_xlim(0, 100); ax.set_xticks([0, 50, 100])
    ax.set_xlabel("Concordant in both databases (%)"); ax.legend(loc="lower right", handlelength=1, borderaxespad=0.1)
    h = L[(L.marker == "HRR") & (L.db == "MIMIC-IV")].set_index("step").OR
    a0.text(46.6, 19.6, "Agreement between databases\nis common for laboratory values\nand falls with severity adjustment.", fontsize=8, va="top", color=C["ink"], linespacing=1.3)
    a0.text(46.6, 10.6, f"Of 8 published stroke markers,\nonly glucose stayed concordant.\nHRR, MIMIC-IV: {h['S1']:.2f} → {h['S4_full']:.2f} per SD.", fontsize=7.5, va="top", color="#444444", linespacing=1.3)
    save(fig, out, "Graphical_abstract")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("--res", required=True); ap.add_argument("--out", required=True)
    a = ap.parse_args(); os.makedirs(a.out, exist_ok=True)
    for f in (fig1, fig2, fig3, fig4, fig5, graphical):
        f(a.res, a.out); print("done", f.__name__)
