"""PCA replicates across seeds (seeds 1-4; seed 0 is the original from 04_prep.py), so the PCA baseline has
5 runs like the scVI configs. PCA has no training randomness: the seed only sets the ARPACK start vector, so
replicates are expected to coincide. This script measures how far they actually differ, then scores the
within-pair malignant vs normal AUROC (same CV as 06_metrics.py) for all 5 PCA runs.
Trap (scIB) metrics for the new runs: python 11_trap_aml.py pca10_seed1 ... pca10_seed4"""
import numpy as np, pandas as pd, scanpy as sc
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import RepeatedStratifiedKFold, cross_val_score
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler
import os, sys; sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))  # scripts/ holds common.py
from common import *

a = sc.read_h5ad(COHORT); o = a.obs
Z0 = np.load(f"{LAT}/pca10_seed0.npy")
for s in range(1, 5):
    b = a.copy(); sc.pp.pca(b, n_comps=30, random_state=s)
    Z = b.obsm["X_pca"][:, :N_LATENT]; np.save(f"{LAT}/pca10_seed{s}.npy", Z)
    sign = np.sign((Z * Z0).sum(0))                     # PC signs are arbitrary
    print(f"seed {s}: max |PC - PC_seed0| after sign alignment = {np.abs(Z * sign - Z0).max():.2e}", flush=True)

pairs = pd.read_csv(f"{RES}/pairs.csv")
clf = lambda: make_pipeline(StandardScaler(), LogisticRegression(max_iter=2000, class_weight="balanced"))
def cv_auc(Z, y):
    k = int(min(5, y.sum(), (1 - y).sum()))
    return cross_val_score(clf(), Z, y, cv=RepeatedStratifiedKFold(n_splits=k, n_repeats=3, random_state=0),
                           scoring="roc_auc").mean()
rows = []
for s in range(5):
    Z = np.load(f"{LAT}/pca10_seed{s}.npy")
    for _, p in pairs.iterrows():
        m = (o.pair == p.pair).values
        rows.append(dict(embedding="pca10", seed=s, pair=p.pair, metric="auroc", value=cv_auc(Z[m], o.malignant.values[m])))
r = pd.DataFrame(rows); r.to_csv(f"{RES}/pair_metrics_pca_reps.csv", index=False)
print(r.groupby("seed").value.median().round(4).to_string())
