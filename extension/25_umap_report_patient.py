"""fig23 (written report, Figure 2): UMAPs of the three embeddings in the study design, side by side, seed 0:
PCA 10 PCs (baseline), scVI no batch key (control), scVI batch = patient (test).
Top row: malignant vs normal; bottom row: the three patients with the most cells highlighted. Same colours as fig18."""
import numpy as np, pandas as pd, scanpy as sc, matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager as fm
import os, sys; sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))  # scripts/ holds common.py
from common import *

fm.fontManager.addfont(ARIAL)
plt.rcParams.update({"font.family": fm.FontProperties(fname=ARIAL).get_name(), "font.size": 13})
BLUE, ORANGE, GREY, INK, GREEN = "#2a78d6", "#eb6834", "#c9c8c0", "#14213D", "#1baf7a"

a = sc.read_h5ad(COHORT); o = a.obs
pat = o.patient.astype(str).values; mal = o.malignant.astype(int).values
top = ["AML328", "AML707B", "AML556"]
pat_c = pd.Series(pat).map(dict(zip(top, [BLUE, ORANGE, GREEN]))).fillna(GREY).values
st_c = np.where(mal == 1, ORANGE, BLUE)
order = np.random.default_rng(0).permutation(a.n_obs)
EMB = [("pca10", "PCA\n(baseline)"), ("scvi_nobatch", "scVI, no batch key\n(control)"),
       ("scvi_patient", "scVI, batch = patient\n(test)")]

fig, ax = plt.subplots(2, 3, figsize=(16, 9.4))
for i, (e, name) in enumerate(EMB):
    a.obsm["Z"] = np.load(f"{LAT}/{e}_seed0.npy")[:, :10]
    sc.pp.neighbors(a, use_rep="Z", n_neighbors=15); sc.tl.umap(a, random_state=0); U = a.obsm["X_umap"][order]
    g = pat_c[order] == GREY
    ax[1, i].scatter(*U[g].T, c=GREY, s=1, lw=0, rasterized=True)
    ax[1, i].scatter(*U[~g].T, c=pat_c[order][~g], s=1.5, lw=0, rasterized=True)
    ax[0, i].scatter(*U.T, c=st_c[order], s=1, lw=0, rasterized=True)
    ax[0, i].set_title(name, fontsize=18, color=INK)
    for r in (0, 1):
        ax[r, i].set_xticks([]); ax[r, i].set_yticks([])
        for s in ax[r, i].spines.values(): s.set_visible(False)
ax[1, 0].set_ylabel("batch (patient)", fontsize=16); ax[0, 0].set_ylabel("malignant vs normal", fontsize=16)
h1 = [plt.Line2D([], [], marker="o", ls="", color=c, ms=8, label=l) for l, c in
      [("AML328", BLUE), ("AML707B", ORANGE), ("AML556", GREEN), ("other patients\n/ healthy", GREY)]]
h2 = [plt.Line2D([], [], marker="o", ls="", color=c, ms=8, label=l) for l, c in [("malignant", ORANGE), ("normal", BLUE)]]
ax[1, 2].legend(handles=h1, frameon=False, fontsize=14, loc="center left", bbox_to_anchor=(1, 0.5))
ax[0, 2].legend(handles=h2, frameon=False, fontsize=14, loc="center left", bbox_to_anchor=(1, 0.5))
plt.tight_layout(); plt.savefig(f"{FIG}/fig23_umap_report_patient.png", dpi=150); plt.close()
print(o.patient.value_counts().head(6)); print("fig23 written")
