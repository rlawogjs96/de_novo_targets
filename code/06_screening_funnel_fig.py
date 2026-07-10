# ============================================================
# 06_screening_funnel_fig.py
# produces artifact: screening_funnel.png
# version_id: fa5a0016-b9a8-41b9-b826-e216d12bda4e
# environment: maxcore
# ============================================================

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import matplotlib

# skill:figure-style kernel.py (auto-injected on skill load)
META_GREY = "#888888"


def apply_figure_style(*, frame="open", font=None, sizes=(8, 7, 6), grid=False):
    import matplotlib as mpl
    if frame not in ("open", "boxed", "none"):
        raise ValueError(f"frame must be 'open'|'boxed'|'none', got {frame!r}")

    try:
        import os, sys, glob, matplotlib.font_manager as fm
        fdir = os.path.join(os.environ.get("CONDA_PREFIX") or sys.prefix, "fonts")
        if os.path.isdir(fdir):
            known = {f.fname for f in fm.fontManager.ttflist}
            for f in glob.glob(os.path.join(fdir, "*.ttf")):
                if f not in known:
                    fm.fontManager.addfont(f)
    except Exception:
        pass
    base, secondary, tick = sizes
    boxed = (frame == "boxed")
    rc = {
        "font.family": "sans-serif",
        "font.size": base,
        "axes.labelsize": base,
        "axes.titlesize": base,
        "legend.fontsize": secondary,
        "xtick.labelsize": tick,
        "ytick.labelsize": tick,
        "axes.linewidth": 0.6,
        "xtick.direction": "out", "ytick.direction": "out",
        "xtick.major.size": 3, "ytick.major.size": 3,
        "xtick.major.width": 0.6, "ytick.major.width": 0.6,
        "axes.spines.top": boxed, "axes.spines.right": boxed,
        "axes.spines.left": frame != "none", "axes.spines.bottom": frame != "none",
        "axes.grid": bool(grid),
        "legend.frameon": False,
        "figure.dpi": 200,
        "savefig.dpi": 300,
        "savefig.bbox": "tight",
        "axes.titleweight": "normal",
        "axes.titlelocation": "left",
        "axes.labelweight": "normal",
        "lines.linewidth": 1.2,
        "patch.linewidth": 0.6,
        "pdf.fonttype": 42, "ps.fonttype": 42,
    }
    if font:
        rc["font.sans-serif"] = [font, "DejaVu Sans"]
    mpl.rcParams.update(rc)


def panel_letter(ax, letter, dx=-0.18, dy=1.02, case="lower", fontsize=None):
    import matplotlib.pyplot as plt
    if fontsize is None:
        fontsize = plt.rcParams.get("font.size", 8) + 1
    s = letter.lower() if case == "lower" else letter.upper()
    ax.text(dx, dy, s, transform=ax.transAxes,
            fontweight="bold", fontsize=fontsize, va="bottom", ha="left")


apply_figure_style()

# Corrected stage labels — 3,295 is abx-specific-title + non-peptide; cytotox removal is at the 2,481 step
stages = ["Orphan polyketides\n(NP Classifier PK,\nno MIBiG link)",
          "Antibacterial title\nsignal",
          "Antibacterial-specific title,\nnon-peptide classes",
          "Non-cytotoxic classes + MW,\nscored for novelty",
          "Verified shortlist\n(BGC unknown/incomplete)"]
counts = [31656, 4431, 3295, 2481, 8]
y = np.arange(len(stages))[::-1]

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12, 5), gridspec_kw={"width_ratios":[1.1,1]})
colA="#2166ac"
for yi,(c,lab) in zip(y, zip(counts,stages)):
    ax1.barh(yi, c, color=colA, alpha=0.85, height=0.62)
    ax1.text(c*1.15 if c>50 else c+400, yi, f"{c:,}", va="center", ha="left", fontsize=8, fontweight="bold")
ax1.set_yticks(y); ax1.set_yticklabels(stages, fontsize=7.5)
ax1.set_xscale("log"); ax1.set_xlim(3,120000); ax1.set_xlabel("Compounds (log scale)")
ax1.set_title("Screening funnel: 31,656 orphan polyketides → 8 verified", fontsize=9)
ax1.set_xticks([10,100,1000,10000,100000]); ax1.set_xticklabels(["10","100","1k","10k","100k"])
for s in ["top","right"]: ax1.spines[s].set_visible(False)

# Panel B unchanged (BGC verification outcome)
bgc = pd.read_csv("/Users/lukecarlate/.claude-science/orgs/aa806d1d-4792-48d8-b6f9-2776513e2070/artifacts/proj_626471bc5c85/792dbbb1-f71e-4051-8798-d6b6ec3a3b61/v4eef3078_bgc_status.csv")
outcome = {"KEEP: BGC unknown": (bgc.verdict.str.startswith("KEEP") & (bgc.bgc_status=="unknown")).sum(),
           "KEEP: BGC partial/\nproposed only": (bgc.verdict.str.startswith("KEEP") & (bgc.bgc_status=="partial_proposed")).sum(),
           "DROP: BGC already\ncharacterized": ((bgc.verdict=="DROP") & (bgc.bgc_status=="characterized")).sum(),
           "DROP: cytotoxic /\nwrong activity": ((bgc.verdict=="DROP") & (bgc.bgc_status!="characterized")).sum()}
labels=list(outcome); vals=[int(v) for v in outcome.values()]; cols=["#1b7837","#762a83","#b2182b","#d6604d"]
xb=np.arange(len(labels))
ax2.bar(xb, vals, color=cols, alpha=0.9, width=0.62)
for xi,v in zip(xb,vals): ax2.text(xi, v+0.18, str(v), ha="center", fontsize=9, fontweight="bold")
ax2.set_xticks(xb); ax2.set_xticklabels(labels, fontsize=7); ax2.set_ylabel("Top candidates (n=18)"); ax2.set_ylim(0,9.5)
ax2.set_title("BGC-status verification of top candidates", fontsize=9)
for s in ["top","right"]: ax2.spines[s].set_visible(False)
panel_letter(ax1,"a"); panel_letter(ax2,"b")
fig.tight_layout(); fig.savefig("screening_funnel.png", dpi=200, bbox_inches="tight")