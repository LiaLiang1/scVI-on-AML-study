"""Uncorrected baseline on D0 AML + healthy BM: within-patient malignant vs normal separability,
and patient-clustering of malignant vs normal cells (the structure scVI would try to remove)."""
import numpy as np, pandas as pd, scanpy as sc, matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import cross_val_score, StratifiedKFold
from sklearn.neighbors import NearestNeighbors
D = "/project2/sli68423_1316/users/yueshan/fproject"
a = sc.read_h5ad(f"{D}/data/vangalen2019.h5ad")
a = a[((a.obs.group == "AML") & (a.obs.day == 0)) | (a.obs.group == "healthy")].copy()
a = a[a.obs.PredictionRefined.isin(["malignant", "normal"])].copy()
a.obs["lineage"] = a.obs.CellType.astype(str).str.replace("-like", "", regex=False)
a.layers["counts"] = a.X.copy()
sc.pp.normalize_total(a, 1e4); sc.pp.log1p(a)
sc.pp.highly_variable_genes(a, n_top_genes=2000)
sc.pp.pca(a, n_comps=30, mask_var="highly_variable")
Z = a.obsm["X_pca"]; o = a.obs
print(a)

rows = []
cv = StratifiedKFold(5, shuffle=True, random_state=0)
for (p, l), d in o[o.group == "AML"].groupby(["patient", "lineage"], observed=True):
    y = (d.PredictionRefined == "malignant").values
    if y.sum() >= 20 and (~y).sum() >= 20:
        idx = o.index.get_indexer(d.index)
        auc = cross_val_score(LogisticRegression(max_iter=2000, class_weight="balanced"),
                              Z[idx], y, cv=cv, scoring="roc_auc").mean()
        rows.append(dict(patient=p, lineage=l, n_mal=y.sum(), n_norm=(~y).sum(), auroc_pca=round(auc, 3)))
r = pd.DataFrame(rows); print("\nwithin patient x lineage malignant-vs-normal AUROC (uncorrected PCA, 5-fold):\n", r)
print("median AUROC:", r.auroc_pca.median())

# patient purity of kNN neighborhoods (k=30), split by malignant/normal
nn = NearestNeighbors(n_neighbors=31).fit(Z); _, ind = nn.kneighbors(Z)
pat = o.patient.values
purity = (pat[ind[:, 1:]] == pat[:, None]).mean(1)
o["same_patient_frac"] = purity
print("\nkNN same-patient fraction (k=30):")
print(o.groupby(["group", "PredictionRefined"], observed=True).same_patient_frac.describe()[["count", "mean", "50%"]])

sc.pp.neighbors(a, n_pcs=30); sc.tl.umap(a, random_state=0)
fig, ax = plt.subplots(1, 3, figsize=(20, 6))
for axi, c in zip(ax, ["patient", "PredictionRefined", "lineage"]):
    sc.pl.umap(a, color=c, ax=axi, show=False, s=4, legend_fontsize=7)
plt.tight_layout(); plt.savefig(f"{D}/outputs/eda_umap_uncorrected.png", dpi=130)
r.to_csv(f"{D}/outputs/eda_pairs_auroc.csv", index=False)
