"""Build the analysis cohort (AML all timepoints + healthy BM, labelled cells only), select HVGs,
define testable patient x lineage pairs, and compute the uncorrected PCA references (E0)."""
import os, numpy as np, pandas as pd, scanpy as sc
import os, sys; sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))  # scripts/ holds common.py
from common import *

os.makedirs(LAT, exist_ok=True); os.makedirs(RES, exist_ok=True)
a = sc.read_h5ad(RAW_H5AD)
keep = a.obs.group.isin(["AML", "healthy"]) & a.obs.PredictionRefined.isin(["malignant", "normal"])
a = a[keep].copy()
o = a.obs
o["lineage"] = o.CellType.astype(str).str.replace("-like", "", regex=False)
o["malignant"] = (o.PredictionRefined == "malignant").astype(int)
o["mut_pos"] = o.MutTranscripts.astype(str).ne("nan").astype(int)
o["cycling"] = (o.CyclingBinary.astype(str) == "yes").astype(int)

# testable pairs: same patient, same myeloid lineage, >= MIN_PER_CLASS malignant and normal (AML only)
aml = o[(o.group == "AML") & o.lineage.isin(MYELOID)]
ct = aml.groupby(["patient", "lineage"], observed=True).malignant.agg(n_mal="sum", n="size")
ct["n_norm"] = ct.n - ct.n_mal
pairs = ct[(ct.n_mal >= MIN_PER_CLASS) & (ct.n_norm >= MIN_PER_CLASS)].reset_index()
pairs["pair"] = pairs.patient.astype(str) + "|" + pairs.lineage
pairs[["pair", "patient", "lineage", "n_mal", "n_norm"]].to_csv(f"{RES}/pairs.csv", index=False)
key = o.patient.astype(str) + "|" + o.lineage
o["pair"] = np.where(key.isin(pairs.pair) & (o.group == "AML"), key, "none")
print(f"cohort: {a.n_obs} cells; {len(pairs)} pairs from {pairs.patient.nunique()} patients")
print(pairs.to_string(index=False))

a.layers["counts"] = a.X.copy()
sc.pp.filter_genes(a, min_cells=10)
sc.pp.highly_variable_genes(a, n_top_genes=N_HVG, flavor="seurat_v3", layer="counts")
a = a[:, a.var.highly_variable].copy()
sc.pp.normalize_total(a, 1e4); sc.pp.log1p(a)
sc.pp.pca(a, n_comps=30)
np.save(f"{LAT}/pca10_seed0.npy", a.obsm["X_pca"][:, :N_LATENT])
np.save(f"{LAT}/pca30_seed0.npy", a.obsm["X_pca"])
for c in o.columns:
    if a.obs[c].dtype == object:
        a.obs[c] = a.obs[c].astype(str)
a.write_h5ad(COHORT, compression="gzip")
print(a)
