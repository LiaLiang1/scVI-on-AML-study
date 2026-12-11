"""Slide figures, round 2:
  fig9  positive control: bars (mean of seeds, from zero) + 95% CI + seed dots, scIB reference marked
  fig10 extension: before (scVI, no batch key) vs after (scVI, batch = patient) per metric, one shared axis
  fig11 within-patient AUROC per patient (n = 9): no batch key vs batch = patient"""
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
BLUE, ORANGE, GREY, INK, GRID = "#2a78d6", "#eb6834", "#c9c8c0", "#14213D", "#e6e5df"

# ---------- fig9: positive control (NMI, ARI): bars from zero, 95% CI, seeds, dashed scIB reference ----------
BAR, REFC, REFTXT = "#9AC4DB", "#ACA1BE", "#5E5470"          # REFTXT: darker shade of the reference colour, for readable text
ref = pd.read_csv(f"{D}/data/scib/scib_reproducibility_metrics.csv", index_col=0).loc["/pancreas/metrics/unscaled/hvg/scvi_embed"]
runs = pd.concat([pd.read_csv(f, index_col=0).iloc[:, 0] for f in sorted(glob.glob(f"{RES}/pancreas/scvi_seed*_metrics.csv"))], axis=1)
mets = [("NMI_cluster/label", "NMI"), ("ARI_cluster/label", "ARI")]
n = runs.shape[1]; tq = stats.t.ppf(0.975, n - 1)
fig, ax = plt.subplots(figsize=(10, 6))
for i, (k, lab) in enumerate(mets):
    x = runs.loc[k].astype(float).values; m, h = x.mean(), tq * x.std(ddof=1) / np.sqrt(n)
    ax.bar(i, m, width=0.5, color=BAR, zorder=2)
    ax.scatter(i + np.linspace(-0.15, 0.15, n), x, s=26, color="#FBFBF8", ec=INK, lw=0.7, zorder=3)
    ax.errorbar(i, m, yerr=h, color=INK, capsize=12, lw=2.5, zorder=4)
    r = float(ref[k])
    ax.plot([i - 0.36, i + 0.36], [r, r], color=REFC, lw=3.5, ls=(0, (4, 2.5)), zorder=5)
    ax.text(i + 0.39, r, f"{r:.3f}", va="center", color=REFTXT, fontsize=17, fontweight="bold")
    ax.text(i, 0.05, f"{m:.3f}", ha="center", color=INK, fontsize=18, fontweight="bold", zorder=6)
ax.set_xticks(range(len(mets))); ax.set_xticklabels([l for _, l in mets], fontsize=19)
ax.set_ylim(0, 1.05); ax.set_xlim(-0.55, 1.75); ax.set_ylabel("Score", fontsize=16)
ax.grid(axis="y", color=GRID, lw=0.8); ax.set_axisbelow(True)
h1 = [plt.Rectangle((0, 0), 1, 1, color=BAR, label=f"Ours: mean of {n} seeds"),
      plt.Line2D([], [], color=INK, lw=2.5, label="95% CI"),
      plt.Line2D([], [], marker="o", ls="", color="#FBFBF8", mec=INK, label="seeds"),
      plt.Line2D([], [], color=REFC, lw=3.5, ls=(0, (4, 2.5)), label="scIB released table")]
fig.legend(handles=h1, frameon=False, fontsize=14, loc="upper center", ncol=4)
plt.tight_layout(rect=[0, 0, 1, 0.92]); plt.savefig(f"{FIG}/fig9_control_bars.png", dpi=200); plt.close()

# ---------- fig10: extension, before vs after patient correction for each metric, one shared axis ----------
tr = pd.concat([pd.read_csv(f, index_col=0).iloc[:, 0].rename(os.path.basename(f)[:-4])
                for f in glob.glob(f"{RES}/trap/*.csv")], axis=1).T
tr["emb"] = tr.index.str.replace(r"_seed\d+$", "", regex=True)
rows = [("celltype:iLISI", "iLISI, batch = patient\n(batch removal)", "#AABCDB", "#C0D6EA"),
        ("state:cLISI", "cLISI, malignant/normal labels\n(bio-conservation)", "#B5A8CA", "#826BA2"),
        ("celltype:cLISI", "cLISI, cell-type labels\n(bio-conservation)", "#E0BBD0", "#CA81A9")]
fig, ax = plt.subplots(figsize=(13, 5.6)); W = 0.36
for j, (c, lab, c_before, c_after) in enumerate(rows):
    y = tr[tr.emb == "scvi_nobatch"][c].astype(float).values; x = tr[tr.emb == "scvi_patient"][c].astype(float).values
    for off, v, col, tag in [(-W / 2 - 0.01, y, c_before, "before"), (W / 2 + 0.01, x, c_after, "after")]:
        m, h = v.mean(), stats.t.ppf(0.975, len(v) - 1) * v.std(ddof=1) / np.sqrt(len(v))
        ax.bar(j + off, m, width=W, color=col, zorder=2)
        ax.scatter(j + off + np.linspace(-0.08, 0.08, len(v)), v, s=22, color="#FBFBF8", ec=INK, lw=0.7, zorder=3)
        ax.errorbar(j + off, m, yerr=h, color=INK, capsize=8, lw=2, zorder=4)
        ax.text(j + off, m + 0.035, f"{m:.3f}", ha="center", fontsize=14, color=INK, fontweight="bold")
        ax.text(j + off, -0.075, tag, ha="center", fontsize=13, color="#55554f")
    d = x.mean() - y.mean(); vx, vy = x.var(ddof=1) / len(x), y.var(ddof=1) / len(y); se = np.sqrt(vx + vy)
    df = se ** 4 / (vx ** 2 / (len(x) - 1) + vy ** 2 / (len(y) - 1)); h = stats.t.ppf(0.975, df) * se
    top = max(x.mean(), y.mean()) + 0.13
    ax.text(j, top, f"change {d:+.3f}  [{d - h:+.3f}, {d + h:+.3f}]", ha="center", fontsize=14, color=INK)
ax.set_xticks(range(len(rows))); ax.set_xticklabels([r[1] for r in rows], fontsize=15)
ax.tick_params(axis="x", pad=26, length=0)
ax.set_ylim(0, 1.2); ax.set_yticks(np.arange(0, 1.01, 0.2)); ax.set_xlim(-0.6, 2.6)
ax.set_ylabel("Score (higher = better)")
ax.grid(axis="y", color=GRID, lw=0.8); ax.set_axisbelow(True)
plt.tight_layout(); plt.savefig(f"{FIG}/fig10_extension_before_after.png", dpi=200); plt.close()

# ---------- fig11: per-patient AUROC, no batch vs patient ----------
LB, DB = "#C0D6EA", "#3E6FB0"   # light blue = no batch key, clearly darker blue = batch = patient
pm = pd.read_csv(f"{RES}/pair_metrics.csv"); pm = pm[(pm.metric == "auroc") & pm.embedding.isin(["scvi_nobatch", "scvi_patient"])]
pp = pm.groupby(["embedding", "pair"]).value.mean().reset_index()
pp["patient"] = pp.pair.str.split("|").str[0]
npairs = pp[pp.embedding == "scvi_nobatch"].groupby("patient").size()
w = pp.groupby(["patient", "embedding"]).value.mean().unstack()
w["delta"] = w.scvi_patient - w.scvi_nobatch; w = w.sort_values("delta")
fig, ax = plt.subplots(figsize=(10, 6.4))
for i, (pt, r) in enumerate(w.iterrows()):
    ax.plot([r.scvi_nobatch, r.scvi_patient], [i, i], color="#8a8a85", lw=2.5, zorder=1)
    ax.scatter(r.scvi_nobatch, i, s=130, color=LB, zorder=3, ec=INK, lw=1)
    ax.scatter(r.scvi_patient, i, s=130, color=DB, zorder=3, ec=INK, lw=1)
    ax.text(1.025, i, f"{r.delta:+.3f}", va="center", fontsize=14, color=INK)
ax.set_yticks(range(len(w))); ax.set_yticklabels(list(w.index), fontsize=14)
ax.axvline(0.5, color="#8a8a85", lw=1.2, ls="--"); ax.text(0.505, -0.9, "chance", fontsize=13, color="#55554f")
ax.set_xlim(0.45, 1.02); ax.set_ylim(-1.2, len(w) - 0.4)
ax.set_xlabel("Malignant vs normal AUROC (mean over the patient’s pairs and 5 seeds)")
ax.text(1.025, len(w) - 0.55, "change", fontsize=13, color="#55554f")
h3 = [plt.Line2D([], [], marker="o", ls="", color=LB, mec=INK, ms=12, label="light = scVI, no batch key"),
      plt.Line2D([], [], marker="o", ls="", color=DB, mec=INK, ms=12, label="dark = scVI, batch = patient")]
ax.legend(handles=h3, frameon=False, fontsize=14, loc="lower left", bbox_to_anchor=(0, 1.0), ncol=2)
plt.tight_layout(); plt.savefig(f"{FIG}/fig11_patient_auroc.png", dpi=200); plt.close()
print(w.round(3).to_string()); print("patients lower:", int((w.delta < 0).sum()), "of", len(w))

# ---------- fig12: trap, both families across embeddings; dots = seeds/replicates, black line = mean ----------
BATCH = ["ASW_label/batch", "PCR_batch", "graph_conn", "iLISI"]; BIO = ["NMI_cluster/label", "ARI_cluster/label", "ASW_label", "cLISI"]
tr["batch_score"] = tr[[f"celltype:{k}" for k in BATCH]].astype(float).mean(1)
tr["bio_celltype"] = tr[[f"celltype:{k}" for k in BIO]].astype(float).mean(1)
tr["bio_state"] = tr[[f"state:{k}" for k in BIO]].astype(float).mean(1)
pm_all = pd.concat([pd.read_csv(f"{RES}/pair_metrics.csv").query("metric == 'auroc' and embedding != 'pca10'"),
                    pd.read_csv(f"{RES}/pair_metrics_pca_reps.csv")])
auc = pm_all.groupby(["embedding", "seed"]).value.median()
tr["malignant_auroc"] = [auc[(e, int(i.split("seed")[1]))] for e, i in zip(tr.emb, tr.index)]
EMB = ["pca10", "scvi_nobatch", "scvi_patient", "scvi_sample"]
LAB = {"pca10": "PCA", "scvi_nobatch": "scVI\nno batch", "scvi_patient": "scVI\npatient", "scvi_sample": "scVI\nsample"}
panels = [("batch_score", "Batch removal\n(scIB batch metrics)"), ("bio_celltype", "Bio-conservation,\ncell-type labels"),
          ("bio_state", "Bio-conservation,\nmalignant/normal labels"), ("malignant_auroc", "Within-patient\nmalignant vs normal AUROC")]
fig, axs = plt.subplots(1, 4, figsize=(17, 4.6))
for x, (c, title) in zip(axs, panels):
    for i, e in enumerate(EMB):
        v = tr[tr.emb == e][c].values
        x.scatter(i + np.linspace(-0.12, 0.12, len(v)), v, s=40, color=BLUE, ec="white", lw=0.6, zorder=3, alpha=0.85)
    m = [tr[tr.emb == e][c].mean() for e in EMB]
    x.plot(range(len(EMB)), m, color="black", lw=2.2, marker="_", ms=22, mew=2.5, zorder=4)
    x.set_xticks(range(len(EMB))); x.set_xticklabels([LAB[e] for e in EMB], fontsize=13)
    x.set_title(title, fontsize=15, color=INK); x.grid(axis="y", color=GRID, lw=0.8); x.set_axisbelow(True)
    lo, hi = tr[c].min(), tr[c].max(); pad = (hi - lo) * 0.15 + 0.01; x.set_ylim(lo - pad, hi + pad)
    x.tick_params(axis="y", labelsize=12); x.set_xlim(-0.5, 3.5)
axs[0].set_ylabel("Score (dots = 5 runs, line = mean)", fontsize=14)
plt.tight_layout(); plt.savefig(f"{FIG}/fig12_trap_slide.png", dpi=200); plt.close()
print(tr.groupby("emb")[[p[0] for p in panels]].agg(["mean", "std"]).reindex(EMB).round(4).to_string())
