"""Two slide-ready figures: the extension result on both scIB metric families with 95% CIs (fig7),
and a compact UMAP of scVI without vs with patient correction (fig8)."""
import glob, os, numpy as np, pandas as pd, scanpy as sc, matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager as fm
from scipy import stats
import os, sys; sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))  # scripts/ holds common.py
from common import *

fm.fontManager.addfont(ARIAL)
plt.rcParams.update({"font.family": fm.FontProperties(fname=ARIAL).get_name(), "font.size": 13,
                     "axes.spines.top": False, "axes.spines.right": False, "axes.edgecolor": "#8a8a85",
                     "axes.labelcolor": "#33332f", "xtick.color": "#55554f", "ytick.color": "#55554f"})
BLUE, ORANGE, GREY, INK = "#2a78d6", "#eb6834", "#c9c8c0", "#14213D"

# ---- fig7: iLISI and state-label cLISI, seeds + mean with 95% CI ----
tr = pd.concat([pd.read_csv(f, index_col=0).iloc[:, 0].rename(os.path.basename(f)[:-4])
                for f in glob.glob(f"{RES}/trap/*.csv")], axis=1).T
tr["emb"] = tr.index.str.replace(r"_seed\d+$", "", regex=True)
EMB = ["pca10", "scvi_nobatch", "scvi_patient"]
LAB = {"pca10": "PCA\n(baseline)", "scvi_nobatch": "scVI, no batch\n(control)", "scvi_patient": "scVI, patient\n(extension)"}
COL = {"pca10": GREY, "scvi_nobatch": BLUE, "scvi_patient": ORANGE}
fig, axs = plt.subplots(1, 2, figsize=(12, 5.2))
for ax, (c, title) in zip(axs, [("celltype:iLISI", "Batch removal: graph iLISI (patient)\nhigher = patients more mixed"),
                                ("state:cLISI", "Bio-conservation: graph cLISI (state labels)\nhigher = malignant/normal kept apart")]):
    for i, e in enumerate(EMB):
        v = tr[tr.emb == e][c].astype(float).values
        ax.scatter(np.full(len(v), i) + np.linspace(-0.08, 0.08, len(v)), v, s=40, color=COL[e], ec="white", lw=0.8, zorder=3)
        if len(v) > 1:
            h = stats.t.ppf(0.975, len(v) - 1) * v.std(ddof=1) / np.sqrt(len(v))
            ax.errorbar(i + 0.22, v.mean(), yerr=h, fmt="o", color=INK, ms=6, capsize=6, lw=2, zorder=4)
    ax.set_xticks(range(len(EMB))); ax.set_xticklabels([LAB[e] for e in EMB])
    ax.set_title(title, fontsize=14, color=INK); ax.grid(axis="y", color="#e6e5df", lw=0.8); ax.set_axisbelow(True)
    ax.set_xlim(-0.5, 2.6)
axs[0].set_ylabel("Score (dots = seeds; black = mean ± 95% CI)")
plt.tight_layout(); plt.savefig(f"{FIG}/fig7_extension_two_metrics.png", dpi=200); plt.close()

# ---- fig8: UMAP, scVI no batch vs batch = patient; coloured by patient and by state ----
a = sc.read_h5ad(COHORT); o = a.obs
top = ["AML328", "AML707B", "AML556"]
pat_c = o.patient.astype(str).map(dict(zip(top, [BLUE, ORANGE, "#1baf7a"]))).fillna(GREY).values
st_c = np.where(o.malignant == 1, ORANGE, BLUE)
order = np.random.default_rng(0).permutation(a.n_obs)
fig, ax = plt.subplots(2, 2, figsize=(11, 9.6))
for i, (e, name) in enumerate([("scvi_nobatch", "scVI, no batch key"), ("scvi_patient", "scVI, batch = patient")]):
    a.obsm["Z"] = np.load(f"{LAT}/{e}_seed0.npy")
    sc.pp.neighbors(a, use_rep="Z", n_neighbors=15); sc.tl.umap(a, random_state=0); U = a.obsm["X_umap"][order]
    g = pat_c[order] == GREY
    ax[0, i].scatter(*U[g].T, c=GREY, s=1, lw=0, rasterized=True)
    ax[0, i].scatter(*U[~g].T, c=pat_c[order][~g], s=1.5, lw=0, rasterized=True)
    ax[1, i].scatter(*U.T, c=st_c[order], s=1, lw=0, rasterized=True)
    ax[0, i].set_title(name, fontsize=16, color=INK)
    for r in (0, 1): ax[r, i].set_xticks([]); ax[r, i].set_yticks([]); ax[r, i].spines[["left", "bottom"]].set_visible(False)
ax[0, 0].set_ylabel("coloured by patient", fontsize=14); ax[1, 0].set_ylabel("malignant vs normal", fontsize=14)
h1 = [plt.Line2D([], [], marker="o", ls="", color=c, ms=7, label=l) for l, c in
      [("AML328", BLUE), ("AML707B", ORANGE), ("AML556", "#1baf7a"), ("other patients / healthy", GREY)]]
h2 = [plt.Line2D([], [], marker="o", ls="", color=c, ms=7, label=l) for l, c in [("malignant", ORANGE), ("normal", BLUE)]]
ax[0, 1].legend(handles=h1, frameon=False, fontsize=11, loc="center left", bbox_to_anchor=(1, 0.5))
ax[1, 1].legend(handles=h2, frameon=False, fontsize=11, loc="center left", bbox_to_anchor=(1, 0.5))
plt.tight_layout(); plt.savefig(f"{FIG}/fig8_umap_before_after.png", dpi=170); plt.close()
print("fig7, fig8 written")
