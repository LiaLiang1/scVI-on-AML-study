"""fig19: dumbbell of every scIB metric computed on the AML cohort, before (scVI, no batch key) -> after
(scVI, batch = patient), mean of 5 seeds. Light = before, dark = after (same palette as fig14).
'*' = Welch 95% CI of the change (5 vs 5 seeds) excludes zero."""
import glob, os, numpy as np, pandas as pd, matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager as fm
from scipy import stats
import os, sys; sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))  # scripts/ holds common.py
from common import *

fm.fontManager.addfont(ARIAL); fm.fontManager.addfont(ARIAL_BOLD)
plt.rcParams.update({"font.family": fm.FontProperties(fname=ARIAL).get_name(), "font.size": 14,
                     "axes.spines.top": False, "axes.spines.right": False, "axes.edgecolor": "#8a8a85",
                     "axes.labelcolor": "#33332f", "xtick.color": "#33332f", "ytick.color": "#33332f"})
INK = "#14213D"
tr = pd.concat([pd.read_csv(f, index_col=0).iloc[:, 0].rename(os.path.basename(f)[:-4])
                for f in glob.glob(f"{RES}/trap/*.csv")], axis=1).T
tr["emb"] = tr.index.str.replace(r"_seed\d+$", "", regex=True)

BLUE, PINK, PURP = ("#C0D6EA", "#AABCDB"), ("#E0BBD0", "#CA81A9"), ("#B5A8CA", "#826BA2")
groups = [("Batch removal (batch = patient)", BLUE,
           [("celltype:iLISI", "iLISI"), ("celltype:PCR_batch", "PCR batch"),
            ("celltype:ASW_label/batch", "ASW batch"), ("celltype:graph_conn", "Graph connectivity")]),
          ("Bio-conservation, cell-type labels (15 lineages)", PINK,
           [("celltype:NMI_cluster/label", "NMI"), ("celltype:ARI_cluster/label", "ARI"),
            ("celltype:ASW_label", "ASW cell type"), ("celltype:cLISI", "cLISI")]),
          ("Bio-conservation, malignant-aware states (21, e.g. GMP vs GMP-like)", PURP,
           [("state:NMI_cluster/label", "NMI"), ("state:ARI_cluster/label", "ARI"),
            ("state:ASW_label", "ASW cell state"), ("state:cLISI", "cLISI")])]

def welch_sig(a, b):
    va, vb = a.var(ddof=1) / len(a), b.var(ddof=1) / len(b); se = np.sqrt(va + vb)
    if se == 0: return True
    df = se ** 4 / (va ** 2 / (len(a) - 1) + vb ** 2 / (len(b) - 1))
    d = b.mean() - a.mean(); h = stats.t.ppf(0.975, df) * se
    return (d - h) * (d + h) > 0

fig, ax = plt.subplots(figsize=(14, 7.4))
y, ticks, labels, out = 0, [], [], []
for gname, (cb, ca), rows in groups:
    ax.text(-0.17, y, gname, transform=ax.get_yaxis_transform(), ha="left", va="center", fontsize=14.5,
            fontweight="bold", color=INK, clip_on=False)
    y -= 1
    for c, lab in rows:
        a = tr[tr.emb == "scvi_nobatch"][c].astype(float).values; b = tr[tr.emb == "scvi_patient"][c].astype(float).values
        if abs(b.mean() - a.mean()) > 0.03:
            ax.annotate("", xy=(b.mean(), y), xytext=(a.mean(), y),
                        arrowprops=dict(arrowstyle="-|>", color="#8a8a85", lw=2, mutation_scale=15, shrinkA=7, shrinkB=7), zorder=2)
        ax.scatter(a.mean(), y, s=150, color=cb, ec=INK, lw=1, zorder=3)
        ax.scatter(b.mean(), y, s=150, color=ca, ec=INK, lw=1, zorder=3)
        sig = welch_sig(a, b)
        ax.text(1.03, y, f"{a.mean():.3f}  →  {b.mean():.3f}{'  *' if sig else ''}", transform=ax.get_yaxis_transform(),
                va="center", ha="left", fontsize=14, color="#33332f", clip_on=False)
        ticks.append(y); labels.append(lab); out.append((c, a.mean(), b.mean(), sig)); y -= 1
    y -= 0.3
ax.set_yticks(ticks); ax.set_yticklabels(labels, fontsize=14); ax.tick_params(axis="y", length=0)
ax.set_ylim(y + 0.6, 0.6); ax.set_xlim(0, 1); ax.set_xticks(np.arange(0, 1.01, 0.2))
ax.set_xlabel("scIB score (higher = better)"); ax.spines["left"].set_visible(False)
ax.text(1.03, 1.0, "before → after", transform=ax.transAxes, ha="left", va="bottom", fontsize=14, fontweight="bold", color=INK)
lg = [plt.Line2D([], [], marker="o", ls="", color="#E3E3DE", mec=INK, ms=11, label="light = before (scVI, no batch key)"),
      plt.Line2D([], [], marker="o", ls="", color="#8A8A85", mec=INK, ms=11, label="dark = after (scVI, batch = patient)"),
      plt.Line2D([], [], ls="", label="* 95% CI of the change excludes 0 (5 seeds)")]
fig.legend(handles=lg, frameon=False, fontsize=13, loc="upper center", ncol=3, bbox_to_anchor=(0.5, 1.0))
fig.subplots_adjust(left=0.17, right=0.80, top=0.90, bottom=0.10); plt.savefig(f"{FIG}/fig19_all_metrics_dumbbell.png", dpi=200); plt.close()
print(pd.DataFrame(out, columns=["metric", "before", "after", "sig"]).round(3).to_string(index=False))
