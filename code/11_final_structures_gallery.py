# ============================================================
# 11_final_structures_gallery.py
# produces artifact: final_structures.png
# version_id: 04228703-3be2-4806-8bab-7d81cd510174
# environment: maxcore
# ============================================================

import pandas as pd
from rdkit import Chem
from rdkit.Chem import Draw
from rdkit.Chem.Draw import rdMolDraw2D
import matplotlib.pyplot as plt, matplotlib.image as mpimg
from io import BytesIO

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


short = pd.read_csv("/Users/lukecarlate/.claude-science/orgs/aa806d1d-4792-48d8-b6f9-2776513e2070/artifacts/proj_626471bc5c85/6d0f1018-dac2-4eeb-ae60-c44454a86cac/ve3a48ebc_orphan_antibacterial_polyketides.csv")
final = short[~short["bgc_status"].str.startswith("characterized")].reset_index(drop=True)

# labels
verdict_lbl = {"KEEP": "KEEP", "KEEP_caveat": "KEEP (cytotox caveat)", "KEEP_tentative": "KEEP (tentative)"}
imgs = []
for _, r in final.iterrows():
    m = Chem.MolFromSmiles(r["smiles"])
    d = rdMolDraw2D.MolDraw2DCairo(430, 330)
    d.drawOptions().legendFontSize = 16
    rdMolDraw2D.PrepareAndDrawMolecule(d, m)
    d.FinishDrawing()
    imgs.append(mpimg.imread(BytesIO(d.GetDrawingText())))

fig, axes = plt.subplots(2, 3, figsize=(13, 8.5))
axes = axes.ravel()
for i, (_, r) in enumerate(final.iterrows()):
    ax = axes[i]; ax.imshow(imgs[i]); ax.axis("off")
    v = verdict_lbl.get(r["verdict"], r["verdict"])
    ax.set_title(f"{i+1}. {r['name']}  [{v}]\n{r['mol_formula']} · MW {r['mol_weight']:.0f} · BGC: {r['bgc_status']}",
                 fontsize=9.5, fontweight="bold", pad=4)
axes[5].axis("off")
axes[5].text(0.5, 0.5, "5 orphan antibacterial\npolyketides\n(BGC unknown / incomplete)\n\nGram-positive or Na⁺-NQR–selective\nactivity; low mammalian\ncytotoxicity (caveats noted)",
             ha="center", va="center", fontsize=11, style="italic",
             bbox=dict(boxstyle="round", fc="#f0f0f0", ec="#888"))
fig.suptitle("Final shortlist — orphan antibacterial polyketides", fontsize=13, fontweight="bold", y=0.99)
fig.tight_layout(rect=[0, 0, 1, 0.97])
fig.savefig("final_structures.png", dpi=200, bbox_inches="tight")