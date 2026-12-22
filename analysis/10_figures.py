"""Figures 1-3 for the Critical Care submission, drawn from aggregate result files only.

Double-column width (170 mm), white background, thin lines, one hue per cohort (stroke slate blue,
sepsis muted crimson) and greys for the permutation references. Bold lowercase panel letters with a
short regular-weight header. Outputs: PNG 300 dpi, TIFF 600 dpi (LZW), PDF (vector).
"""
import os, sys
import numpy as np, pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.transforms as mtrans
from matplotlib.patches import Rectangle, Polygon
from matplotlib.lines import Line2D

R = os.environ.get("RES_DIR", os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "results"))
NULL = os.path.join(R, "null")
OUT = os.environ.get("FIG_OUT", ".")

BASE, SMALL, LETTER = 8, 7.5, 10
plt.rcParams.update({
    "font.family": "sans-serif", "font.sans-serif": ["Arial", "Liberation Sans", "DejaVu Sans"],
    "font.size": BASE, "axes.labelsize": BASE, "xtick.labelsize": SMALL, "ytick.labelsize": SMALL,
    "axes.spines.top": False, "axes.spines.right": False, "axes.linewidth": 0.6, "axes.edgecolor": "#333333",
    "xtick.major.width": 0.6, "ytick.major.width": 0.6, "xtick.major.size": 2.5, "ytick.major.size": 2.5,
    "xtick.color": "#333333", "ytick.color": "#333333", "axes.labelcolor": "#222222", "text.color": "#222222",
    "figure.facecolor": "white", "axes.facecolor": "white", "savefig.facecolor": "white",
    "legend.frameon": False, "legend.fontsize": SMALL, "legend.handletextpad": 0.4, "legend.columnspacing": 1.4,
    "legend.borderaxespad": 0.0, "legend.handlelength": 1.4, "pdf.fonttype": 42, "ps.fonttype": 42, "lines.linewidth": 0.9})

INK, MID, BAND = "#222222", "#7F7F7F", "#F3F3F3"
STROKE, SEPSIS = "#2E5E8C", "#A23B4C"
REF_FULL, REF_OAS = "#B8B8B8", "#E1E1E1"
W = 6.69                                   # 170 mm


def head(ax, lt, title, figx, y=1.06):
    base = mtrans.blended_transform_factory(ax.figure.transFigure, ax.transAxes)
    ax.text(figx, y, lt, transform=base, fontsize=LETTER, fontweight="bold", va="baseline", ha="left", color=INK)
    if title:
        ax.text(figx, y, title, transform=mtrans.offset_copy(base, fig=ax.figure, x=12, units="points"),
                fontsize=BASE, va="baseline", ha="left", color=INK)


def save(fig, name):
    fig.savefig(os.path.join(OUT, f"{name}.png"), dpi=300)
    fig.savefig(os.path.join(OUT, f"{name}.tif"), dpi=600, pil_kwargs={"compression": "tiff_lzw"})
    fig.savefig(os.path.join(OUT, f"{name}.pdf"))
    return fig


# ------------------------------------------------------------------------------------------- Figure 1: flowchart
def fig1():
    fl = pd.read_csv(f"{R}/primary/stroke_flow.csv").set_index(["db", "step"])
    sc = pd.read_csv(f"{R}/sepsis/sepsis_cohorts.csv", index_col=0)
    T1 = pd.read_csv(f"{R}/primary/T1_stroke_cohorts.csv", index_col=0)
    g = lambda db, st: fl.loc[(db, st)]
    fig = plt.figure(figsize=(W, 7.4)); ax = fig.add_axes([0, 0, 1, 1]); ax.axis("off")
    ax.set_xlim(-0.5, 66.4); ax.set_ylim(-0.2, 74)
    LW, AH, AW = 0.6, 0.95, 0.36
    boxes = []

    def box(x0, x1, y0, h, text, ha="center", fs=SMALL, ec=INK, lw=LW):
        r = Rectangle((x0, y0), x1 - x0, h, fc="white", ec=ec, lw=lw, joinstyle="miter", zorder=2)
        ax.add_patch(r)
        tx = (x0 + x1) / 2 if ha == "center" else x0 + 0.9
        t = ax.text(tx, y0 + h / 2, text, ha=ha, va="center", fontsize=fs, linespacing=1.25, color=INK, zorder=3)
        boxes.append((r, t))

    def head_(x, y, d):
        pts = [(x, y), (x - AW, y + AH), (x + AW, y + AH)] if d == "down" else [(x, y), (x - AH, y - AW), (x - AH, y + AW)]
        ax.add_patch(Polygon(pts, closed=True, fc=INK, ec="none", zorder=4))

    def path(xs, ys, d):
        xs, ys = list(xs), list(ys)
        if d == "down": ys[-1] += AH * 0.8
        else:           xs[-1] -= AH * 0.8
        ax.add_line(Line2D(xs, ys, color=INK, lw=LW, solid_joinstyle="miter", solid_capstyle="butt", zorder=1))
        head_(xs[-1] if d == "down" else xs[-1] + AH * 0.8, ys[-1] - AH * 0.8 if d == "down" else ys[-1], d)

    H = 6.2
    COL = {"MIMIC-IV": dict(m=(0.3, 14.3), e=(16.8, 32.3)), "eICU-CRD": dict(m=(34.1, 48.1), e=(50.6, 66.1))}
    ROW = {"A": 61.6, "B": 47.6, "C": 33.6, "D": 19.6}
    NXT = {"A": "B", "B": "C", "C": "D"}
    ax.text((0.3 + 32.3) / 2, 71.6, "MIMIC-IV (version 3.1)", ha="center", va="center", fontsize=8.5, fontweight="bold")
    ax.text((34.1 + 66.1) / 2, 71.6, "eICU-CRD (version 2.0)", ha="center", va="center", fontsize=8.5, fontweight="bold")
    for db, c in COL.items():
        (m0, m1), (e0, e1) = c["m"], c["e"]; cx = (m0 + m1) / 2
        a = g(db, "index stays in export"); b = g(db, "stroke phenotype eligible")
        cc = g(db, "+ ICU admission within 48 h of hospital admission"); d = g(db, "+ outcome known (primary cohort)")
        box(m0, m1, ROW["A"], H, f"Index ICU stays of adults\nwith cerebrovascular codes\nn = {a.n:,} ({a.deaths:,} deaths)")
        box(m0, m1, ROW["B"], H, f"Eligible stroke phenotype\nn = {b.n:,} ({b.deaths:,} deaths)")
        box(m0, m1, ROW["C"], H, f"ICU admission ≤48 h after\nhospital admission\nn = {cc.n:,} ({cc.deaths:,} deaths)")
        hosp = "161 hospitals" if db == "eICU-CRD" else "1 hospital"
        box(m0, m1, ROW["D"], H, f"Stroke cohort\n{hosp}\nn = {d.n:,} ({d.deaths:,} deaths)", ec=STROKE, lw=1.0)
        ex = [("A", a.n - b.n, "TIA, traumatic hemorrhage,\nhistory or sequela codes, or\nischemic and hemorrhagic\ncodes in the same stay"),
              ("B", b.n - cc.n, "ICU admission >48 h after\nhospital admission"),
              ("C", cc.n - d.n, "In-hospital outcome\nnot recorded")]
        for k, n, why in ex:
            top_next = ROW[NXT[k]] + H; ymid = (ROW[k] + top_next) / 2; hE = 7.0
            box(e0, e1, ymid - hE / 2, hE, f"Excluded (n = {n:,})\n{why}", ha="left", fs=7)
            path([cx, cx], [ROW[k], top_next], "down")
            path([cx, e0], [ymid, ymid], "right")
    GY, SPL = 7.2, 16.4
    icu, sd = T1.loc["Patients, n"], T1.loc["In-hospital death"]
    (m0, m1), (e0, e1) = COL["MIMIC-IV"]["m"], COL["MIMIC-IV"]["e"]
    cxm, cxs = (m0 + m1) / 2, (e0 + e1) / 2
    num = lambda s: int(str(s).replace(",", ""))
    box(m0, m1, GY, H, f"ICU-level first unit\nn = {num(icu['MIMIC-IV ICU-level']):,} ({sd['MIMIC-IV ICU-level'].split(' (')[0]} deaths)\nSteps S1 to S4")
    box(e0, e1, GY, H, f"Step-down first unit\nn = {num(icu['MIMIC-IV step-down']):,} ({sd['MIMIC-IV step-down'].split(' (')[0]} deaths)\nStep S1 only")
    path([cxm, cxm], [ROW["D"], GY + H], "down")
    path([cxm, cxs, cxs], [SPL, SPL, GY + H], "down")
    (m0, m1) = COL["eICU-CRD"]["m"]; cxe = (m0 + m1) / 2
    pe = g("eICU-CRD", "+ outcome known (primary cohort)")
    box(m0, m1, GY, H, f"All index stays in ICUs\nn = {pe.n:,} ({pe.deaths:,} deaths)\nSteps S1 to S4")
    path([cxe, cxe], [ROW["D"], GY + H], "down")
    sm, si, se = sc.loc["MIMIC-IV all"], sc.loc["MIMIC-IV ICU-level"], sc.loc["eICU-CRD"]
    box(0.3, 32.3, 0.4, 4.8, f"Sepsis cohort (Sepsis-3 criteria)\nn = {int(sm.n):,} ({int(sm.deaths):,} deaths); {int(si.n):,} with ICU-level first unit", ec=SEPSIS, lw=1.0)
    box(34.1, 66.1, 0.4, 4.8, f"Sepsis cohort (APACHE admission diagnosis)\nn = {int(se.n):,} ({int(se.deaths):,} deaths); {int(se.hospitals)} hospitals", ec=SEPSIS, lw=1.0)
    fig.canvas.draw(); rd = fig.canvas.get_renderer(); bad = []; pad = 0.02 * fig.dpi
    for r, t in boxes:
        rb, tb = r.get_window_extent(rd), t.get_window_extent(rd)
        if tb.x0 < rb.x0 + pad or tb.x1 > rb.x1 - pad or tb.y0 < rb.y0 + pad or tb.y1 > rb.y1 - pad:
            bad.append(t.get_text().split("\n")[0])
    print("Figure 1 text outside its box:", bad or "none")
    return save(fig, "Figure1")


# ------------------------------------------------------------------------------------------- Figure 2: replication vs reference
STEPS = [("S1", "S1"), ("S2", "S2"), ("S3", "S3"), ("S4_labfree_OASIS", "S4\nOASIS"), ("S4_full", "S4\nfull")]


def _null(pre, tag):
    return (pd.read_csv(f"{NULL}/null_{pre}{tag}_reps.csv"), pd.read_csv(f"{NULL}/null_{pre}{tag}_summary.csv").set_index("statistic"))


def fig2():
    fig, axes = plt.subplots(2, 2, figsize=(W, 5.3), gridspec_kw=dict(height_ratios=[1.25, 1]))
    fig.subplots_adjust(left=0.085, right=0.985, top=0.93, bottom=0.17, wspace=0.26, hspace=0.42)
    n = len(STEPS); x = np.arange(n)
    for j, (pre, col, mk, name) in enumerate([("", STROKE, "o", "Stroke"), ("sepsis_", SEPSIS, "s", "Sepsis")]):
        rf, sf = _null(pre, "full10"); ro, so = _null(pre, "oasis10")
        figx = 0.010 if j == 0 else 0.505
        # top: observed and references
        ax = axes[0, j]
        ax.axvspan(2.5, n - 0.42, color=BAND, lw=0, zorder=0)
        for i, (st, _) in enumerate(STEPS):
            k = f"{st}_concordant"
            for dx, Rr, c in [(-0.14, rf, REF_FULL), (0.14, ro, REF_OAS)]:
                lo, hi, mu = 100 * Rr[k].quantile(.025), 100 * Rr[k].quantile(.975), 100 * Rr[k].mean()
                ax.add_patch(Rectangle((i + dx - 0.1, lo), 0.2, max(hi - lo, 0.7), fc=c, ec="none", zorder=1))
                ax.plot([i + dx - 0.1, i + dx + 0.1], [mu, mu], color="#555555", lw=1.0, zorder=2, solid_capstyle="butt")
        obs = [100 * sf.loc[f"{st}_concordant", "observed"] for st, _ in STEPS]
        ax.plot(x[:3], obs[:3], color=col, lw=1.0, zorder=3)
        ax.plot(x, obs, mk, ms=5.2, color=col, mec="white", mew=0.6, zorder=4, ls="none")
        for i, v in enumerate(obs):
            ax.text(i, v + 4.2, f"{v:.0f}", ha="center", va="bottom", fontsize=6.8, color=col)
        ax.set_xticks(x); ax.set_xticklabels([l for _, l in STEPS]); ax.set_xlim(-0.55, n - 0.42)
        ax.set_ylim(0, 100); ax.set_yticks(range(0, 101, 20))
        ax.set_ylabel("Measures replicated (%)" if j == 0 else "")
        head(ax, "ab"[j], f"{name}: observed and permutation reference", figx)
        # bottom: excess over reference
        ax = axes[1, j]
        ax.axvspan(2.5, n - 0.42, color=BAND, lw=0, zorder=0)
        ax.axhline(0, color=MID, lw=0.6, ls=(0, (3, 2)), zorder=1)
        for dx, Rr, Ss, filled in [(-0.12, rf, sf, True), (0.12, ro, so, False)]:
            ys, lo, hi = [], [], []
            for st, _ in STEPS:
                k = f"{st}_concordant"; ex = 100 * (Ss.loc[k, "observed"] - Rr[k])
                ys.append(ex.mean()); lo.append(ex.quantile(.025)); hi.append(ex.quantile(.975))
            ys, lo, hi = map(np.array, (ys, lo, hi))
            ax.vlines(x + dx, lo, hi, color=col, lw=0.9, zorder=2)
            ax.hlines(np.r_[lo, hi], np.r_[x + dx, x + dx] - 0.05, np.r_[x + dx, x + dx] + 0.05, color=col, lw=0.9, zorder=2)
            ax.plot(x + dx, ys, mk, ms=3.6, color=col, mfc=col if filled else "white", mec=col, mew=0.9, ls="none", zorder=3)
        ax.set_xticks(x); ax.set_xticklabels([l for _, l in STEPS]); ax.set_xlim(-0.55, n - 0.42)
        ax.set_ylim(-10, 80); ax.set_yticks(range(0, 81, 20))
        ax.set_ylabel("Excess over reference\n(percentage points)" if j == 0 else "")
        head(ax, "cd"[j], f"{name}: excess over the permutation reference", figx)
    hs = [Line2D([], [], marker="o", ls="-", color=STROKE, mec="white", ms=5), Line2D([], [], marker="s", ls="-", color=SEPSIS, mec="white", ms=5),
          Rectangle((0, 0), 1, 1, fc=REF_FULL, ec="none"), Rectangle((0, 0), 1, 1, fc=REF_OAS, ec="none"),
          Line2D([], [], marker="o", ls="none", color=INK, ms=4.5), Line2D([], [], marker="o", ls="none", color=INK, mfc="white", ms=4.5)]
    fig.legend(hs, ["Observed, stroke", "Observed, sepsis", "Reference, strata of full severity score", "Reference, strata of laboratory-free OASIS",
                    "Excess over full-score reference", "Excess over OASIS reference"],
               loc="lower center", ncol=3, bbox_to_anchor=(0.53, 0.0), handlelength=1.8, columnspacing=1.5)
    return save(fig, "Figure2")


# ------------------------------------------------------------------------------------------- Figure 3: eight markers
MK = [("Glucose", "Glucose"), ("AnionGap", "Anion gap"), ("GLR", "GLR"), ("RPR", "RPR"), ("LAR", "LAR"), ("RAR", "RAR"), ("BAR", "BAR"), ("HRR", "HRR")]
LAD = [("S1", "S1", "#BCCAD8"), ("S3", "S3", "#7F9CB8"), ("S4_labfree_OASIS", "S4 OASIS", "#4C7299"), ("S4_full", "S4 full", "#1F3F5F")]


def fig3():
    T = pd.read_csv(f"{R}/primary/T2_marker_ladder.csv").set_index(["marker", "db", "step"])
    A = pd.read_csv(f"{R}/primary/delta_AUROC.csv")
    fig = plt.figure(figsize=(W, 3.9))
    gs = fig.add_gridspec(1, 3, width_ratios=[1, 1, 0.95], left=0.085, right=0.985, top=0.885, bottom=0.2, wspace=0.12)
    axs = [fig.add_subplot(gs[0, i]) for i in range(3)]
    nm = len(MK); off = np.linspace(0.27, -0.27, len(LAD))
    for j, db in enumerate(["MIMIC-IV", "eICU-CRD"]):
        ax = axs[j]
        for r in range(nm):
            if r % 2 == 0: ax.axhspan(nm - 1 - r - 0.5, nm - 1 - r + 0.5, color="#F6F6F6", lw=0, zorder=0)
        ax.axvline(1, color=MID, lw=0.6, ls=(0, (3, 2)), zorder=1)
        for r, (m, _) in enumerate(MK):
            y0 = nm - 1 - r
            for (st, _, c), d in zip(LAD, off):
                row = T.loc[(m, db, st)]
                ax.plot([row.lo, row.hi], [y0 + d] * 2, color=c, lw=1.0, zorder=2, solid_capstyle="butt")
                ax.plot(row.OR, y0 + d, "o", ms=3.6, color=c, mfc=c if row.p < 0.05 else "white", mec=c, mew=0.9, zorder=3)
        ax.set_xscale("log"); ax.set_xlim(0.6, 2.3); ax.xaxis.set_minor_locator(matplotlib.ticker.NullLocator())
        ax.set_xticks([0.7, 1, 1.5, 2]); ax.set_xticklabels(["0.7", "1", "1.5", "2"])
        ax.set_ylim(-0.6, nm - 0.4); ax.set_yticks(range(nm))
        ax.set_yticklabels([lab for _, lab in MK][::-1] if j == 0 else [])
        ax.tick_params(axis="y", length=0)
        ax.set_xlabel("Odds ratio per SD (95% CI)")
        head(ax, "ab"[j], f"Stroke, {db}", 0.010 if j == 0 else (axs[1].get_position().x0 - 0.03))
    ax = axs[2]
    for r in range(nm):
        if r % 2 == 0: ax.axhspan(nm - 1 - r - 0.5, nm - 1 - r + 0.5, color="#F6F6F6", lw=0, zorder=0)
    ax.axvline(0, color=MID, lw=0.6, ls=(0, (3, 2)), zorder=1)
    for r, (m, _) in enumerate(MK):
        y0 = nm - 1 - r
        for db, d, c, mk in [("MIMIC-IV", 0.15, "#333333", "o"), ("eICU-CRD", -0.15, "#8A8A8A", "s")]:
            a = A[(A.marker == m) & A.benchmark.str.startswith(db)].iloc[0]
            sig = a.lo > 0
            ax.plot([100 * a.lo, 100 * a.hi], [y0 + d] * 2, color=c, lw=1.0, zorder=2, solid_capstyle="butt")
            ax.plot(100 * a.dAUROC, y0 + d, mk, ms=3.8, color=c, mfc=c if sig else "white", mec=c, mew=0.9, zorder=3)
    ax.set_xlim(-1.5, 3.0); ax.set_xticks([-1, 0, 1, 2, 3]); ax.set_ylim(-0.6, nm - 0.4); ax.set_yticks(range(nm)); ax.set_yticklabels([])
    ax.tick_params(axis="y", length=0)
    ax.set_xlabel("Change in AUROC ×100 (95% CI)")
    head(ax, "c", "Incremental discrimination", axs[2].get_position().x0 - 0.03)
    hs = [Line2D([], [], marker="o", ls="-", color=c, mfc=c, mec=c, ms=3.8, lw=1.0) for _, _, c in LAD] + \
         [Line2D([], [], marker="o", ls="-", color="#333333", ms=3.8, lw=1.0), Line2D([], [], marker="s", ls="-", color="#8A8A8A", ms=3.8, lw=1.0)]
    fig.legend(hs, [lab for _, lab, _ in LAD] + ["MIMIC-IV (vs SAPS-II)", "eICU-CRD (vs APACHE IVa)"], loc="lower center", ncol=6,
               bbox_to_anchor=(0.53, 0.0), handlelength=1.8, columnspacing=1.3)
    return save(fig, "Figure3")


if __name__ == "__main__":
    which = sys.argv[1:] or ["1", "2", "3"]
    figs = {"1": fig1, "2": fig2, "3": fig3}
    for w in which:
        f = figs[w]()
        try:
            res = render_check(f, final_width_in=W, min_pt=6.5)   # noqa: F821 (provided by the figure helpers when loaded)
            print(f"Figure {w}", {k: v for k, v in res.items() if v} or "clean")
        except NameError:
            pass
        plt.close(f)
