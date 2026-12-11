"""Slide figures, round 3 (alternatives to bar plots):
  fig13 positive control on the actual score scale: seeds, mean, 95% prediction interval, scIB value
  fig14 extension as a dumbbell: before (scVI, no batch key) -> after (scVI, batch = patient), one 0-1 axis"""
import glob, os, numpy as np, pandas as pd, matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager as fm
from scipy import stats
import os, sys; sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))  # scripts/ holds common.py
from common import *

fm.fontManager.addfont(ARIAL); fm.fontManager.addfont(ARIAL_BOLD)
plt.rcParams.update({"font.family": fm.FontProperties(fname=ARIAL).get_name(), "font.size": 15,
                     "axes.spines.top": False, "axes.spines.right": False, "axes.edgecolor": "#8a8a85",
                     "axes.labelcolor": "#33332f", "xtick.color": "#33332f", "ytick.color": "#33332f"})
INK, GRID, SEED, REFC, REFTXT = "#14213D", "#e6e5df", "#9AC4DB", "#ACA1BE", "#5E5470"

# ---------- fig13: actual NMI / ARI per seed, mean, 95% prediction interval, scIB value as a dashed line ----------
ref = pd.read_csv(f"{D}/data/scib/scib_reproducibility_metrics.csv", index_col=0).loc["/pancreas/metrics/unscaled/hvg/scvi_embed"]
runs = pd.concat([pd.read_csv(f, index_col=0).iloc[:, 0] for f in sorted(glob.glob(f"{RES}/pancreas/scvi_seed*_metrics.csv"))], axis=1)
mets = [("NMI_cluster/label", "NMI"), ("ARI_cluster/label", "ARI")]
n = runs.shape[1]; tq = stats.t.ppf(0.975, n - 1)
fig, ax = plt.subplots(figsize=(12, 5.2))
for i, (k, lab) in enumerate(mets):
    yy = len(mets) - 1 - i
    v = runs.loc[k].astype(float).values; m, s_ = v.mean(), v.std(ddof=1); pi = tq * s_ * np.sqrt(1 + 1 / n); r = float(ref[k])
    ax.plot([m - pi, m + pi], [yy, yy], color=INK, lw=2.5, zorder=2)
    for e in (m - pi, m + pi): ax.plot([e, e], [yy - 0.1, yy + 0.1], color=INK, lw=2.5, zorder=2)
    ax.scatter(v, np.full(n, yy - 0.25) + np.linspace(-0.04, 0.04, n), s=50, color=SEED, ec=INK, lw=0.6, zorder=3)
    ax.scatter(m, yy, s=160, color="white", ec=INK, lw=2.2, zorder=4)
    ax.plot([r, r], [yy - 0.36, yy + 0.32], color=REFC, lw=3.5, ls=(0, (4, 2.5)), zorder=1)
    ax.text(r, yy + 0.38, f"scIB {r:.4f}", ha="center", color=REFTXT, fontsize=15, fontweight="bold")
    ax.text(m, yy - 0.4, f"ours {m:.4f}", ha="center", va="top", color=INK, fontsize=14, fontweight="bold")
    ax.text(0.9605, yy, f"95% PI\n[{m - pi:.4f}, {m + pi:.4f}]",
            va="center", fontsize=14, color=INK, linespacing=1.4)
ax.set_yticks(range(len(mets))); ax.set_yticklabels([l for _, l in mets][::-1], fontsize=19)
ax.set_ylim(-0.7, len(mets) - 0.35); ax.set_xlim(0.90, 0.972); ax.set_xticks(np.arange(0.90, 0.9601, 0.01))
ax.set_xlabel("Score")
ax.spines["left"].set_visible(False); ax.tick_params(axis="y", length=0)
h = [plt.Line2D([], [], marker="o", ls="", color=SEED, mec=INK, ms=8, label=f"our seeds (n = {n})"),
     plt.Line2D([], [], marker="o", ls="", color="white", mec=INK, mew=2, ms=11, label="our mean"),
     plt.Line2D([], [], color=INK, lw=2.5, label="95% prediction interval (PI), one run"),
     plt.Line2D([], [], color=REFC, lw=3.5, ls=(0, (4, 2.5)), label="scIB released value")]
fig.legend(handles=h, frameon=False, fontsize=13, loc="upper center", ncol=4)
plt.tight_layout(rect=[0, 0, 1, 0.92]); plt.savefig(f"{FIG}/fig13_control_values.png", dpi=200); plt.close()

# ---------- fig14: dumbbell, before -> after ----------
tr = pd.concat([pd.read_csv(f, index_col=0).iloc[:, 0].rename(os.path.basename(f)[:-4])
                for f in glob.glob(f"{RES}/trap/*.csv")], axis=1).T
tr["emb"] = tr.index.str.replace(r"_seed\d+$", "", regex=True)
rows = [("celltype:iLISI", "iLISI, batch = patient\n(batch removal)", "#C0D6EA", "#3E6FB0"),
        ("state:cLISI", "cLISI, malignant/normal\n(bio-conservation)", "#B5A8CA", "#826BA2"),
        ("celltype:cLISI", "cLISI, cell type\n(bio-conservation)", "#E0BBD0", "#CA81A9")]
fig, ax = plt.subplots(figsize=(15, 5.4))
for j, (c, lab, cb, ca) in enumerate(rows):
    yy = len(rows) - 1 - j
    y = tr[tr.emb == "scvi_nobatch"][c].astype(float).values; x = tr[tr.emb == "scvi_patient"][c].astype(float).values
    ax.annotate("", xy=(x.mean(), yy), xytext=(y.mean(), yy),
                arrowprops=dict(arrowstyle="-|>", color="#8a8a85", lw=2.5, mutation_scale=18, shrinkA=9, shrinkB=9), zorder=2)
    ax.scatter(y.mean(), yy, s=230, color=cb, ec=INK, lw=1.2, zorder=3)
    ax.scatter(x.mean(), yy, s=230, color=ca, ec=INK, lw=1.2, zorder=3)
    pc = tr[tr.emb == "pca10"][c].astype(float).values.mean()
    ax.scatter(pc, yy + 0.24, s=120, marker="D", color="#9a9a94", ec=INK, lw=0.8, zorder=4)
    ax.text(1.12, yy, f"{pc:.3f}", transform=ax.get_yaxis_transform(), va="center", ha="left", fontsize=15, color="#33332f", clip_on=False)
    ax.text(1.26, yy, f"{y.mean():.3f}  \u2192  {x.mean():.3f}", transform=ax.get_yaxis_transform(),
            va="center", ha="left", fontsize=15, color="#33332f", clip_on=False)
ax.set_yticks(range(len(rows))); ax.set_yticklabels([r[1] for r in rows][::-1], fontsize=15)
ax.set_xlim(0, 1.0); ax.set_ylim(-0.5, len(rows) - 0.3); ax.set_xticks(np.arange(0, 1.01, 0.2))
ax.set_xlabel("Score")
for xh, ht in [(1.12, "PCA"), (1.26, "before \u2192 after")]:
    ax.text(xh, len(rows) - 0.45, ht, transform=ax.get_yaxis_transform(), ha="left", va="center", fontsize=15,
            fontweight="bold", color=INK, clip_on=False)
lg = [plt.Line2D([], [], marker="o", ls="", color="#E3E3DE", mec=INK, ms=13, label="light = scVI, no batch key"),
      plt.Line2D([], [], marker="o", ls="", color="#8A8A85", mec=INK, ms=13, label="dark = scVI, batch = patient"),
      plt.Line2D([], [], marker="D", ls="", color="#9a9a94", mec=INK, ms=10, label="PCA (baseline)")]
ax.legend(handles=lg, frameon=False, fontsize=14, loc="lower left", bbox_to_anchor=(0.0, 1.0), ncol=3, handletextpad=0.4, columnspacing=2)
ax.spines["left"].set_visible(False); ax.tick_params(axis="y", length=0)
plt.tight_layout(); plt.subplots_adjust(right=0.64); plt.savefig(f"{FIG}/fig14_extension_dumbbell.png", dpi=200); plt.close()
print("fig13, fig14 written")
