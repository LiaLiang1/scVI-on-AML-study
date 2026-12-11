"""Positive-control context figures for the scIB pancreas task.
fig20: stacked bar, cells per batch (tech) split by the 14 author cell types.
fig21: 2x2 UMAP, unintegrated PCA (scib HVG, 50 PCs) vs scVI seed 0 (scib wrapper, batch = tech),
       coloured by batch (top) and by cell type (bottom). Same cell-type colours in both figures."""
import sys, numpy as np, pandas as pd, scanpy as sc, matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager as fm
sys.path.insert(0, "/project2/sli68423_1316/users/yueshan/fproject/pylib")
import scib
import os, sys; sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))  # scripts/ holds common.py
from common import *

fm.fontManager.addfont(ARIAL); fm.fontManager.addfont(ARIAL_BOLD)
plt.rcParams.update({"font.family": fm.FontProperties(fname=ARIAL).get_name(), "font.size": 14,
                     "axes.spines.top": False, "axes.spines.right": False, "axes.edgecolor": "#8a8a85",
                     "axes.labelcolor": "#33332f", "xtick.color": "#33332f", "ytick.color": "#33332f"})
INK = "#14213D"
a = sc.read_h5ad(f"{D}/data/scib/human_pancreas_norm_complexBatch.h5ad")
o = a.obs
BATCHES = ["inDrop1", "inDrop2", "inDrop3", "inDrop4", "celseq", "celseq2", "fluidigmc1", "smarter", "smartseq2"]
STUDY = {"inDrop1": "Baron", "inDrop2": "Baron", "inDrop3": "Baron", "inDrop4": "Baron", "celseq": "Grün",
         "celseq2": "Muraro", "fluidigmc1": "Lawlor", "smarter": "Xin", "smartseq2": "Segerstolpe"}
ct = pd.crosstab(o.tech.astype(str), o.celltype.astype(str)).reindex(BATCHES)
TYPES = list(ct.sum().sort_values(ascending=False).index)
CT_COL = dict(zip(TYPES, ["#4E79A7", "#F28E2B", "#59A14F", "#E15759", "#B07AA1", "#76B7B2", "#EDC948",
                          "#9C755F", "#FF9DA7", "#BAB0AC", "#2F4B7C", "#A0CBE8", "#8CD17D", "#D37295"]))
B_COL = dict(zip(BATCHES, ["#08519C", "#3182BD", "#6BAED6", "#9ECAE1", "#E6550D", "#FD8D3C",
                           "#31A354", "#756BB1", "#D6616B"]))   # 4 inDrop donors = shades of one blue

# ---------- fig20: stacked bar ----------
x = np.arange(len(BATCHES)); fig, ax = plt.subplots(figsize=(16, 6.4)); bottom = np.zeros(len(x))
for t in TYPES:
    ax.bar(x, ct[t].values, bottom=bottom, color=CT_COL[t], width=0.72, label=t.replace("_", " "), ec="white", lw=0.4)
    bottom += ct[t].values
for xi, b in zip(x, BATCHES):
    ax.text(xi, bottom[xi] + 50, f"{int(bottom[xi]):,}", ha="center", fontsize=12, color=INK)
ax.set_xticks(x); ax.set_xticklabels([f"{b}\n({STUDY[b]})" for b in BATCHES], fontsize=12.5)
ax.set_ylabel("Number of cells"); ax.set_xlim(-0.6, len(x) - 0.4); ax.set_ylim(0, bottom.max() * 1.08)
ax.legend(frameon=False, fontsize=12.5, loc="center left", bbox_to_anchor=(1.0, 0.5), title="cell type",
          title_fontsize=13, reverse=True)
plt.tight_layout(); plt.savefig(f"{FIG}/fig20_pancreas_composition.png", dpi=200); plt.close()
print(ct.assign(total=ct.sum(1)).to_string())

# ---------- fig21: UMAPs ----------
hvg = scib.pp.hvg_batch(a.copy(), batch_key="tech", target_genes=2000, adataOut=False)
pre = a[:, hvg].copy(); sc.pp.pca(pre, n_comps=50)
EMB = [("Unintegrated (PCA)", pre.obsm["X_pca"]), ("scVI, batch = technology",
       np.load(f"{RES}/pancreas/scvi_seed0_emb.npy"))]
bc = o.tech.astype(str).map(B_COL).values; cc = o.celltype.astype(str).map(CT_COL).values
order = np.random.default_rng(0).permutation(a.n_obs)
plt.rcParams.update({"axes.spines.left": False, "axes.spines.bottom": False})
fig, ax = plt.subplots(2, 2, figsize=(14.5, 11))
for j, (name, Z) in enumerate(EMB):
    u = sc.AnnData(np.zeros((a.n_obs, 1), dtype=np.float32)); u.obsm["Z"] = Z
    sc.pp.neighbors(u, use_rep="Z", n_neighbors=15); sc.tl.umap(u, random_state=0); U = u.obsm["X_umap"][order]
    ax[0, j].scatter(*U.T, c=bc[order], s=1.5, lw=0, rasterized=True)
    ax[1, j].scatter(*U.T, c=cc[order], s=1.5, lw=0, rasterized=True)
    ax[0, j].set_title(name, fontsize=19, color=INK)
    for r in (0, 1): ax[r, j].set_xticks([]); ax[r, j].set_yticks([])
ax[0, 0].set_ylabel("coloured by batch", fontsize=17); ax[1, 0].set_ylabel("coloured by cell type", fontsize=17)
h = lambda d: [plt.Line2D([], [], marker="o", ls="", color=c, ms=9, label=k.replace("_", " ")) for k, c in d.items()]
ax[0, 1].legend(handles=h(B_COL), frameon=False, fontsize=13, loc="center left", bbox_to_anchor=(1, 0.5))
ax[1, 1].legend(handles=h(CT_COL), frameon=False, fontsize=13, loc="center left", bbox_to_anchor=(1, 0.5))
plt.tight_layout(); plt.savefig(f"{FIG}/fig21_pancreas_umap.png", dpi=150); plt.close()
print("fig20, fig21 written")
