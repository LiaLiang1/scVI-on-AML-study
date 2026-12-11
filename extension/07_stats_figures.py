"""Paired statistics across embeddings and the four report figures."""
import os, numpy as np, pandas as pd, scanpy as sc, matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.stats import wilcoxon, spearmanr
from sklearn.neighbors import NearestNeighbors
import os, sys; sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))  # scripts/ holds common.py
from common import *

os.makedirs(FIG, exist_ok=True)
from matplotlib import font_manager as fm
fm.fontManager.addfont(ARIAL)
plt.rcParams.update({"font.family": fm.FontProperties(fname=ARIAL).get_name(), "font.size": 9, "axes.spines.top": False, "axes.spines.right": False,
                     "axes.edgecolor": "#8a8a85", "axes.labelcolor": "#33332f", "xtick.color": "#55554f", "ytick.color": "#55554f"})
BLUE, ORANGE, AQUA, YELLOW, MAGENTA, GREEN, GREY = "#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4", "#008300", "#c9c8c0"
EMB = ["pca10", "scvi_nobatch", "scvi_patient", "scvi_sample"]
LABEL = {"pca10": "PCA\n(uncorrected)", "scvi_nobatch": "scVI\nno batch", "scvi_patient": "scVI\nbatch=patient",
         "scvi_sample": "scVI\nbatch=sample", "pca30": "PCA-30"}

r = pd.read_csv(f"{RES}/pair_metrics.csv")
g = pd.read_csv(f"{RES}/global_metrics.csv")
pairs = pd.read_csv(f"{RES}/pairs.csv")
m = r.groupby(["metric", "embedding", "pair"]).value.mean().reset_index()   # average over seeds
W = lambda met: m[m.metric == met].pivot(index="pair", columns="embedding", values="value")

# ---- summary table: median over pairs, mean +- SD over seeds ----
per_seed = r.groupby(["metric", "embedding", "seed"]).value.median().reset_index()
summ = per_seed.groupby(["metric", "embedding"]).value.agg(["mean", "std", "count"]).round(3)
summ.to_csv(f"{RES}/summary_by_embedding.csv"); print(summ.unstack(0).to_string())
gs = g.groupby(["cells", "embedding"])[["same_patient", "same_patient_expected", "lineage_knn_acc"]].agg(["mean", "std"]).round(3)
gs.to_csv(f"{RES}/summary_global.csv"); print(gs.to_string())

# ---- paired tests: pair level (n=24) and patient level (n=9, pairs averaged within patient) ----
rows = []
for met in ["auroc", "auroc_lopo", "separation", "auroc_genotype", "auroc_cycling"]:
    w = W(met)
    for a_, b_ in [("scvi_patient", "scvi_nobatch"), ("scvi_sample", "scvi_nobatch"),
                   ("scvi_sample", "scvi_patient"), ("scvi_nobatch", "pca10")]:
        if a_ not in w or b_ not in w: continue
        d = (w[a_] - w[b_]).dropna()
        pat = d.groupby(d.index.str.split("|").str[0]).mean()
        rows.append(dict(metric=met, comparison=f"{a_} - {b_}", n_pairs=len(d), median_delta=d.median(),
                         n_drop=int((d < 0).sum()), p_pair=wilcoxon(d).pvalue if len(d) > 5 else np.nan,
                         n_patients=len(pat), median_delta_patient=pat.median(),
                         p_patient=wilcoxon(pat).pvalue if len(pat) > 5 else np.nan))
st = pd.DataFrame(rows).round(4); st.to_csv(f"{RES}/paired_tests.csv", index=False); print(st.to_string(index=False))

med = W("auroc").median()
drop = st[(st.metric == "auroc") & (st.comparison == "scvi_patient - scvi_nobatch")].iloc[0]
verdict = ("ERASED" if med["scvi_patient"] < 0.6 else
           "ATTENUATED" if (drop.p_patient < 0.05 and drop.median_delta_patient < 0) else "PRESERVED")
print(f"\nVERDICT (batch=patient vs no batch): {verdict}; median AUROC {med['scvi_patient']:.3f} vs "
      f"{med['scvi_nobatch']:.3f}, patient-level p={drop.p_patient:.4f}")

# ---- mechanism: per-patient tumour specificity (uncorrected) vs per-patient AUROC drop ----
a = sc.read_h5ad(COHORT); o = a.obs
Z0 = np.load(f"{LAT}/pca10_seed0.npy")
_, ind = NearestNeighbors(n_neighbors=31).fit(Z0).kneighbors(Z0)
pat = o.patient.values
o["same_pat"] = (pat[ind[:, 1:]] == pat[:, None]).mean(1)
spec = o[o.malignant == 1].groupby("patient", observed=True).same_pat.mean()
w = W("auroc"); dpat = (w.scvi_patient - w.scvi_nobatch).groupby(w.index.str.split("|").str[0]).mean()
mech = pd.DataFrame({"specificity": spec.reindex(dpat.index), "delta_auroc": dpat})
rho, p = spearmanr(mech.specificity, mech.delta_auroc)
mech.to_csv(f"{RES}/mechanism_per_patient.csv"); print(f"\nmechanism Spearman rho={rho:.2f} p={p:.3f} (n={len(mech)})")

# ---- Fig 1: UMAPs, rows = embedding, cols = patient / status / lineage ----
top = pairs.groupby("patient").size().sort_values(ascending=False).index[:3].tolist()
pat_col = dict(zip(top, [BLUE, ORANGE, AQUA]))
lin_col = dict(zip(MYELOID, [BLUE, ORANGE, AQUA, YELLOW, MAGENTA, GREEN]))
cols = {"patient": (o.patient.astype(str).map(pat_col).fillna(GREY).values,
                    [(k, v) for k, v in pat_col.items()] + [("other patients / healthy", GREY)]),
        "status": (np.where(o.malignant == 1, ORANGE, BLUE), [("malignant", ORANGE), ("normal", BLUE)]),
        "lineage": (o.lineage.map(lin_col).fillna(GREY).values,
                    [(k, v) for k, v in lin_col.items()] + [("non-myeloid", GREY)])}
fig, ax = plt.subplots(len(EMB), 3, figsize=(10.5, 3.3 * len(EMB)))
order = np.random.default_rng(0).permutation(a.n_obs)
for i, e in enumerate(EMB):
    a.obsm["Z"] = np.load(f"{LAT}/{e}_seed0.npy")
    sc.pp.neighbors(a, use_rep="Z", n_neighbors=15); sc.tl.umap(a, random_state=0)
    U = a.obsm["X_umap"]
    for j, (name, (c, leg)) in enumerate(cols.items()):
        x = ax[i, j]
        if name == "patient":   # grey underneath, highlighted patients on top
            gmask = c[order] == GREY
            x.scatter(*U[order][gmask].T, c=GREY, s=1, lw=0, rasterized=True)
            x.scatter(*U[order][~gmask].T, c=c[order][~gmask], s=1.5, lw=0, rasterized=True)
        else:
            x.scatter(*U[order].T, c=c[order], s=1, lw=0, rasterized=True)
        x.set_xticks([]); x.set_yticks([]); x.spines[["left", "bottom"]].set_visible(False)
        if j == 0: x.set_ylabel(LABEL[e].replace("\n", " "), fontsize=10)
        if i == 0:
            x.set_title({"patient": "Patient", "status": "Malignant vs normal", "lineage": "Cell type"}[name], fontsize=10)
            x.legend(handles=[plt.Line2D([], [], marker="o", ls="", color=v, ms=5, label=k) for k, v in leg],
                     fontsize=7, frameon=False, loc="upper left", bbox_to_anchor=(0, -0.0), ncol=2)
plt.tight_layout(); plt.savefig(f"{FIG}/fig1_umaps.png", dpi=200); plt.close()

# ---- Fig 2: paired AUROC per pair across embeddings ----
fig, axs = plt.subplots(1, 2, figsize=(10, 4.2), sharey=True)
for x, met, title in [(axs[0], "auroc", "Within-patient malignant vs normal"),
                      (axs[1], "auroc_lopo", "Classifier from other patients")]:
    w = W(met)[EMB]
    for _, row in w.iterrows():
        x.plot(range(len(EMB)), row.values, color=GREY, lw=0.8, zorder=1)
    x.scatter(np.repeat(range(len(EMB)), len(w)), w.T.values.ravel(), s=14, color=BLUE, ec="white", lw=0.6, zorder=2)
    x.plot(range(len(EMB)), w.median().values, color=ORANGE, lw=2, marker="o", ms=7, zorder=3, label="median of 24 pairs")
    nul = W("auroc_null")[EMB].median() if met == "auroc" else None
    x.axhline(0.5, color="#8a8a85", lw=1, ls="--"); x.text(len(EMB) - 1, 0.51, "chance", ha="right", fontsize=7, color="#55554f")
    x.set_xticks(range(len(EMB))); x.set_xticklabels([LABEL[e] for e in EMB]); x.set_title(title, fontsize=10)
    x.grid(axis="y", color="#e6e5df", lw=0.6); x.set_axisbelow(True)
axs[0].set_ylabel("AUROC (mean over 5 seeds)"); axs[0].legend(frameon=False, fontsize=8, loc="lower left")
plt.tight_layout(); plt.savefig(f"{FIG}/fig2_paired_auroc.png", dpi=200); plt.close()

# ---- Fig 3: correction strength (normal-cell patient mixing) vs retained separability ----
ps = r[r.metric == "auroc"].groupby(["embedding", "seed"]).value.median()
mix = g[g.cells == "AML_normal"].set_index(["embedding", "seed"]).same_patient
dd = pd.DataFrame({"auroc": ps, "same_patient": mix}).dropna().reset_index()
fig, x = plt.subplots(figsize=(5.2, 4))
for e, c in zip(EMB, [GREY, BLUE, ORANGE, AQUA]):
    s = dd[dd.embedding == e]
    x.scatter(s.same_patient, s.auroc, s=40, color=c, ec="white", lw=0.8, label=LABEL[e].replace("\n", " "))
x.set_xlabel("Normal AML-patient cells: fraction of 30 neighbours\nfrom the same patient (lower = more mixed)")
x.set_ylabel("Median within-pair AUROC"); x.legend(frameon=False, fontsize=8)
x.grid(color="#e6e5df", lw=0.6); x.set_axisbelow(True)
plt.tight_layout(); plt.savefig(f"{FIG}/fig3_tradeoff.png", dpi=200); plt.close()

# ---- Fig 4: mechanism ----
fig, x = plt.subplots(figsize=(5.2, 4))
x.scatter(mech.specificity, mech.delta_auroc, s=40, color=BLUE, ec="white", lw=0.8)
for pt, row in mech.iterrows():
    off = (-4, -10) if pt == "AML707B" else (4, 3)     # AML707B sits next to AML556
    x.annotate(pt, (row.specificity, row.delta_auroc), fontsize=7, color="#55554f", xytext=off, textcoords="offset points",
               ha="right" if off[0] < 0 else "left")
x.axhline(0, color="#8a8a85", lw=1)
x.set_xlabel("Tumour patient-specificity (uncorrected):\nmalignant cells' same-patient neighbour fraction")
x.set_ylabel("AUROC change, batch=patient minus no batch\n(mean over that patient's pairs)")
x.set_title(f"Spearman rho = {rho:.2f}, p = {p:.2f}, n = {len(mech)} patients", fontsize=9)
x.grid(color="#e6e5df", lw=0.6); x.set_axisbelow(True)
plt.tight_layout(); plt.savefig(f"{FIG}/fig4_mechanism.png", dpi=200); plt.close()
print("figures written to", FIG)
