"""Summarise the pancreas positive control (vs scIB reference) and the AML trap analysis; figures 5 and 6."""
import glob, os, numpy as np, pandas as pd, matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager as fm
from scipy.stats import wilcoxon
import os, sys; sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))  # scripts/ holds common.py
from common import *

fm.fontManager.addfont(ARIAL)
plt.rcParams.update({"font.family": fm.FontProperties(fname=ARIAL).get_name(), "font.size": 9,
                     "axes.spines.top": False, "axes.spines.right": False, "axes.edgecolor": "#8a8a85",
                     "axes.labelcolor": "#33332f", "xtick.color": "#55554f", "ytick.color": "#55554f"})
BLUE, ORANGE, AQUA, GREY = "#2a78d6", "#eb6834", "#1baf7a", "#c9c8c0"
BATCH = ["ASW_label/batch", "PCR_batch", "graph_conn", "iLISI"]
BIO = ["NMI_cluster/label", "ARI_cluster/label", "ASW_label", "cLISI"]
NICE = {"NMI_cluster/label": "NMI", "ARI_cluster/label": "ARI", "ASW_label": "Cell-type ASW", "cLISI": "cLISI",
        "ASW_label/batch": "Batch ASW", "PCR_batch": "PC regression", "graph_conn": "Graph connectivity",
        "iLISI": "iLISI", "cell_cycle_conservation": "Cell-cycle conservation",
        "isolated_label_F1": "Isolated label F1", "isolated_label_silhouette": "Isolated label ASW"}

# ---------------- positive control: pancreas ----------------
ref_all = pd.read_csv(f"{D}/data/scib/scib_reproducibility_metrics.csv", index_col=0)
ref = ref_all.loc["/pancreas/metrics/unscaled/hvg/scvi_embed"]
P = f"{RES}/pancreas"
runs = pd.concat([pd.read_csv(f, index_col=0).iloc[:, 0].rename(os.path.basename(f)[:-12])
                  for f in sorted(glob.glob(f"{P}/scvi_seed*_metrics.csv"))], axis=1)
unint = pd.read_csv(f"{P}/unintegrated_pca_metrics.csv", index_col=0).iloc[:, 0]
keep = [k for k in NICE if k in runs.index and runs.loc[k].notna().all()]
pc = pd.DataFrame({"family": ["bio" if k in BIO + ["cell_cycle_conservation", "isolated_label_F1",
                                                   "isolated_label_silhouette"] else "batch" for k in keep],
                   "scIB_reference": ref[keep].astype(float).values,
                   "ours_mean": runs.loc[keep].mean(1).values, "ours_sd": runs.loc[keep].std(1).values,
                   "ours_min": runs.loc[keep].min(1).values, "ours_max": runs.loc[keep].max(1).values,
                   "unintegrated_pca": unint[keep].values}, index=[NICE[k] for k in keep])
pc["diff"] = pc.ours_mean - pc.scIB_reference
pc.round(4).to_csv(f"{RES}/pancreas_positive_control.csv")
print(f"pancreas: {runs.shape[1]} seeds\n", pc.round(4).to_string())
for k in ["NMI", "ARI"]:
    r = pc.loc[k]; ok = abs(r["diff"]) <= 0.03
    print(f"  {k}: ours {r.ours_mean:.4f} +- {r.ours_sd:.4f} (range {r.ours_min:.4f}-{r.ours_max:.4f}) vs ref "
          f"{r.scIB_reference:.4f} -> {'REPRODUCED' if ok else 'NOT reproduced'} (tolerance +-0.03)")

# 95% CI of the seed mean and 95% prediction interval for one new run (t distribution, n-1 df)
from scipy import stats
n = runs.shape[1]; tq = stats.t.ppf(0.975, n - 1)
ci_rows = []
for key, name in [("NMI_cluster/label", "NMI"), ("ARI_cluster/label", "ARI")]:
    x = runs.loc[key].astype(float).values; m, s = x.mean(), x.std(ddof=1); v = float(ref[key])
    ci, pi = tq * s / np.sqrt(n), tq * s * np.sqrt(1 + 1 / n)
    ci_rows.append(dict(metric=name, n_seeds=n, mean=m, sd=s, ci_low=m - ci, ci_high=m + ci, pi_low=m - pi,
                        pi_high=m + pi, reference=v, ref_in_ci=bool(m - ci <= v <= m + ci),
                        ref_in_pi=bool(m - pi <= v <= m + pi), t_test_p=stats.ttest_1samp(x, v).pvalue))
ci_df = pd.DataFrame(ci_rows); ci_df.round(4).to_csv(f"{RES}/pancreas_ci.csv", index=False)
print(f"\n95% intervals from {n} seeds (t={tq:.3f}):\n", ci_df.round(4).to_string(index=False))

fig, ax = plt.subplots(figsize=(7.2, 4))
y = np.arange(len(pc))[::-1]
for i, (name, r) in enumerate(pc.iterrows()):
    vals = runs.loc[keep[i]].values
    ax.scatter(vals, np.full(len(vals), y[i]), s=16, color=BLUE, ec="white", lw=0.5, zorder=3,
               label=f"our scVI ({runs.shape[1]} seeds)" if i == 0 else None)
    ax.scatter(r.scIB_reference, y[i], marker="D", s=34, color=ORANGE, zorder=4, label="scIB reference" if i == 0 else None)
    ax.scatter(r.unintegrated_pca, y[i], marker="o", s=26, facecolor="none", ec="#8a8a85", lw=1, zorder=2,
               label="unintegrated (ours)" if i == 0 else None)
ax.set_yticks(y); ax.set_yticklabels([f"{n}  ({r.family})" for n, r in pc.iterrows()])
ax.set_xlim(-0.02, 1.02); ax.set_xlabel("Score (higher is better)")
ax.grid(axis="x", color="#e6e5df", lw=0.6); ax.set_axisbelow(True)
ax.legend(frameon=False, fontsize=8, loc="lower left", bbox_to_anchor=(0, 1.0), ncol=3)
plt.tight_layout(); plt.savefig(f"{FIG}/fig5_pancreas_positive_control.png", dpi=200); plt.close()

# ---------------- trap: AML ----------------
T = f"{RES}/trap"
tr = pd.concat([pd.read_csv(f, index_col=0).iloc[:, 0].rename(os.path.basename(f)[:-4])
                for f in sorted(glob.glob(f"{T}/*.csv"))], axis=1).T
tr["embedding"] = tr.index.str.replace(r"_seed\d+$", "", regex=True)
tr["batch_score"] = tr[[f"celltype:{k}" for k in BATCH]].mean(1)
tr["bio_celltype"] = tr[[f"celltype:{k}" for k in BIO]].mean(1)
tr["bio_state"] = tr[[f"state:{k}" for k in BIO]].mean(1)
tr["overall_celltype"] = 0.4 * tr.batch_score + 0.6 * tr.bio_celltype        # scIB 40/60 weighting
tr["overall_state"] = 0.4 * tr.batch_score + 0.6 * tr.bio_state
pm = pd.read_csv(f"{RES}/pair_metrics.csv"); pm = pm[(pm.metric == "auroc") & (pm.embedding != "pca10")]
if os.path.exists(f"{RES}/pair_metrics_pca_reps.csv"):                    # 5 PCA replicates (15_pca_replicates.py)
    pm = pd.concat([pm, pd.read_csv(f"{RES}/pair_metrics_pca_reps.csv")])
auc = pm.groupby(["embedding", "seed"]).value.median()
tr["malignant_auroc"] = [auc.get((e, int(i.split("seed")[1])), np.nan) for e, i in zip(tr.embedding, tr.index)]
cols = ["batch_score", "bio_celltype", "bio_state", "overall_celltype", "overall_state", "malignant_auroc"] + \
       [f"celltype:{k}" for k in BATCH + BIO] + [f"state:{k}" for k in BIO]
EMB = ["pca10", "scvi_nobatch", "scvi_patient", "scvi_sample"]
summ = tr.groupby("embedding")[cols].agg(["mean", "std"]).reindex(EMB)
summ.round(4).to_csv(f"{RES}/trap_summary.csv")
# iLISI (batch removal, batch = patient) and cLISI (bio-conservation) for the main AML embeddings
lisi_cols = {"celltype:iLISI": "iLISI (batch = patient)", "state:cLISI": "cLISI (malignant/normal state labels)",
             "celltype:cLISI": "cLISI (cell-type labels)"}
lisi = tr.groupby("embedding")[list(lisi_cols)].agg(["mean", "std"]).reindex(EMB).rename(columns=lisi_cols, level=0)
nb_ = tr[tr.embedding == "scvi_nobatch"]
for e in ["scvi_patient", "scvi_sample"]:
    pt_ = tr[tr.embedding == e]
    for c, lab in lisi_cols.items():
        print(f"{e} vs nobatch {lab}: delta {pt_[c].mean() - nb_[c].mean():+.4f}, all seeds higher "
              f"{bool(pt_[c].min() > nb_[c].max())}, all seeds lower {bool(pt_[c].max() < nb_[c].min())}")
lisi.round(4).to_csv(f"{RES}/aml_lisi_summary.csv"); print(lisi.round(4).to_string())
print("\nAML trap (mean over seeds):\n", tr.groupby("embedding")[cols[:6]].mean().reindex(EMB).round(3).to_string())
print("\nindividual metrics:\n", tr.groupby("embedding")[cols[6:]].mean().reindex(EMB).round(3).T.to_string())
tests = []
for a_, b_ in [("scvi_patient", "scvi_nobatch"), ("scvi_sample", "scvi_nobatch")]:
    A, B = tr[tr.embedding == a_].sort_index(), tr[tr.embedding == b_].sort_index()
    for c in cols[:6]:
        tests.append(dict(comparison=f"{a_} - {b_}", score=c, delta=A[c].mean() - B[c].mean(),
                          seeds_a_all_above_b=bool(A[c].min() > B[c].max()),
                          seeds_a_all_below_b=bool(A[c].max() < B[c].min())))
tests = pd.DataFrame(tests).round(4); tests.to_csv(f"{RES}/trap_tests.csv", index=False); print(tests.to_string(index=False))

LAB = {"pca10": "PCA\nuncorr.", "scvi_nobatch": "scVI\nno batch", "scvi_patient": "scVI\npatient",
       "scvi_sample": "scVI\nsample"}
panels = [("batch_score", "Batch removal\n(scIB batch metrics)"),
          ("bio_celltype", "Bio-conservation,\ncell-type labels"),
          ("bio_state", "Bio-conservation,\nmalignant/normal state labels"),
          ("malignant_auroc", "Within-patient\nmalignant vs normal AUROC")]
fig, axs = plt.subplots(1, 4, figsize=(11, 3.6))
for x, (c, title) in zip(axs, panels):
    for i, e in enumerate(EMB):
        v = tr[tr.embedding == e][c].values
        x.scatter(np.full(len(v), i), v, s=16, color=BLUE, ec="white", lw=0.5, zorder=3)
    m = [tr[tr.embedding == e][c].mean() for e in EMB]
    x.plot(range(len(EMB)), m, color=ORANGE, lw=2, marker="o", ms=6, zorder=4)
    x.set_xticks(range(len(EMB))); x.set_xticklabels([LAB[e] for e in EMB], fontsize=7)
    x.set_title(title, fontsize=9); x.grid(axis="y", color="#e6e5df", lw=0.6); x.set_axisbelow(True)
    lo, hi = np.nanmin(tr[c]), np.nanmax(tr[c]); pad = (hi - lo) * 0.15 + 0.01
    x.set_ylim(lo - pad, hi + pad)
axs[0].set_ylabel("Score (dots = seeds, line = mean)")
plt.tight_layout(); plt.savefig(f"{FIG}/fig6_trap_both_families.png", dpi=200); plt.close()
print("figures 5 and 6 written")
