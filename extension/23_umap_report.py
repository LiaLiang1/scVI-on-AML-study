"""fig22 (written report, Figure 1): UMAPs of the three embeddings, seed 0. Columns: PCA (baseline), scVI no batch key
(control), scVI batch = patient (test). Top row: malignant vs normal; bottom row: the 15 author cell types."""
import numpy as np, pandas as pd, scanpy as sc, matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager as fm
import os, sys; sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))  # scripts/ holds common.py
from common import *

fm.fontManager.addfont(ARIAL)
plt.rcParams.update({"font.family": fm.FontProperties(fname=ARIAL).get_name(), "font.size": 13})
BLUE, ORANGE, INK = "#2a78d6", "#eb6834", "#14213D"
a = sc.read_h5ad(COHORT); o = a.obs
mal = o.malignant.astype(int).values; lin = o.lineage.astype(str).values
ORDER = ["HSC", "Prog", "GMP", "ProMono", "Mono", "cDC", "pDC", "earlyEry", "lateEry", "ProB", "B", "Plasma", "T", "CTL", "NK"]
PAL = ["#1F77B4", "#AEC7E8", "#FF7F0E", "#FFBB78", "#D62728", "#FF9896", "#8C564B", "#E377C2", "#F7B6D2",
       "#BCBD22", "#2CA02C", "#98DF8A", "#9467BD", "#C5B0D5", "#17BECF"]
CT = dict(zip(ORDER, PAL)); assert set(lin) <= set(ORDER)
st_c = np.where(mal == 1, ORANGE, BLUE); ct_c = pd.Series(lin).map(CT).values
order = np.random.default_rng(0).permutation(a.n_obs)
EMB = [("pca10", "PCA (baseline)"), ("scvi_nobatch", "scVI, no batch key (control)"), ("scvi_patient", "scVI, batch = patient (test)")]
fig, ax = plt.subplots(2, 3, figsize=(15.5, 9))
for i, (e, name) in enumerate(EMB):
    a.obsm["Z"] = np.load(f"{LAT}/{e}_seed0.npy")[:, :10]
    sc.pp.neighbors(a, use_rep="Z", n_neighbors=15); sc.tl.umap(a, random_state=0); U = a.obsm["X_umap"][order]
    ax[0, i].scatter(*U.T, c=st_c[order], s=1, lw=0, rasterized=True)
    ax[1, i].scatter(*U.T, c=ct_c[order], s=1, lw=0, rasterized=True)
    ax[0, i].set_title(name, fontsize=17, color=INK)
    for r in (0, 1):
        ax[r, i].set_xticks([]); ax[r, i].set_yticks([])
        for s in ax[r, i].spines.values(): s.set_visible(False)
ax[0, 0].set_ylabel("malignant vs normal", fontsize=15); ax[1, 0].set_ylabel("cell type", fontsize=15)
h = lambda d: [plt.Line2D([], [], marker="o", ls="", color=c, ms=8, label=k) for k, c in d.items()]
ax[0, 2].legend(handles=h({"malignant": ORANGE, "normal": BLUE}), frameon=False, fontsize=13, loc="center left", bbox_to_anchor=(1, 0.5))
ax[1, 2].legend(handles=h(CT), frameon=False, fontsize=12, loc="center left", bbox_to_anchor=(1, 0.5), labelspacing=0.3)
plt.tight_layout(); plt.savefig(f"{FIG}/fig22_umap_report.png", dpi=150); plt.close(); print("fig22 written")
