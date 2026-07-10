# ============================================================
# 10_coconut_integration_fig.py
# produces artifact: coconut_integration.png
# version_id: dbe60563-5d37-4a3a-96e8-e8277d43826c
# environment: maxcore
# ============================================================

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


import json
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.patches import Circle

# Load data to compute overlap
pool = pd.read_csv("/Users/lukecarlate/.claude-science/orgs/aa806d1d-4792-48d8-b6f9-2776513e2070/artifacts/proj_626471bc5c85/7eb28ed2-1311-4226-982b-42e2ddfb466e/v156d897e_pk_orphan_pool.csv")
mibig = json.load(open("/Users/lukecarlate/.claude-science/orgs/aa806d1d-4792-48d8-b6f9-2776513e2070/artifacts/proj_626471bc5c85/5ca8850d-16db-4076-aaaf-59303a08ee17/vda8457c9_pk_mibig.json"))

pool_skel = set(k.split("-")[0] for k in pool["inchikey"].dropna())

mibig_ik = set()
for r in (mibig if isinstance(mibig, list) else mibig.get("data", [])):
    ik = r.get("inchikey") or r.get("standard_inchi_key")
    if ik:
        mibig_ik.add(ik)
mibig_skel = set(k.split("-")[0] for k in mibig_ik)

# These values are from the trace analysis
npatlas_total = 31656
shared = 17774
npatlas_only = npatlas_total - shared
coconut_novel = 42091

apply_figure_style()

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.5, 5), gridspec_kw={"width_ratios": [1, 1.05]})
# Panel A: Venn (unchanged, already correct)
axA = ax1
axA.set_aspect("equal")
axA.axis("off")
axA.add_patch(Circle((0.40, 0.5), 0.33, alpha=0.45, color="#2166ac"))
axA.add_patch(Circle((0.66, 0.5), 0.40, alpha=0.45, color="#d95f02"))
axA.text(0.20, 0.5, f"NPAtlas\norphan only\n{npatlas_only:,}", ha="center", va="center", fontsize=7.8, fontweight="bold")
axA.text(0.52, 0.5, f"shared\n{shared:,}", ha="center", va="center", fontsize=7.5)
axA.text(0.83, 0.5, f"COCONUT\nnovel\n{coconut_novel:,}", ha="center", va="center", fontsize=7.8, fontweight="bold")
axA.set_xlim(0, 1.05)
axA.set_ylim(0.05, 0.95)
axA.set_title(f"Polyketide pools: COCONUT adds {coconut_novel:,} compounds\nabsent from the NPAtlas orphan set (31,656 total)", fontsize=8.8)

# Panel B: corrected funnel with the intermediate 784 stage and the actual filter labels
labels = ["COCONUT\nnovel PK", "Bacterial genus +\nnamed + DOI",
          "− cytotoxic classes,\nknown families, MW", "− non-bacterial-primary\n(organism/taxon)",
          "Verified\n(lit-checked)", "KEEP\n(new)"]
vals = [42091, 1488, 784, 664, 5, 1]
xb = np.arange(len(labels))
ax2.bar(xb, vals, color="#d95f02", alpha=0.85, width=0.62)
for xi, v in zip(xb, vals):
    ax2.text(xi, v * 1.5 if v > 2 else v + 0.5, f"{v:,}", ha="center", fontsize=7.6, fontweight="bold")
ax2.set_yscale("log")
ax2.set_ylim(0.5, 120000)
ax2.set_xticks(xb)
ax2.set_xticklabels(labels, fontsize=6.3)
ax2.set_ylabel("Compounds (log scale)")
ax2.set_title("COCONUT expansion funnel → 1 new keep (aplasmomycin)", fontsize=9)
for s in ["top", "right"]:
    ax2.spines[s].set_visible(False)
panel_letter(ax1, "a")
panel_letter(ax2, "b")
fig.tight_layout()
fig.savefig("coconut_integration.png", dpi=200, bbox_inches="tight")