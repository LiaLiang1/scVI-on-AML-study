"""Confound / shortcut tests for the within-pair malignant-vs-normal signal.
  T1 depth   : scVI models library size as a nuisance. Can depth alone separate the classes,
               and does regressing depth out of each embedding change the scVI-vs-control gap?
  T2 timepoint: normal cells in a pair come mostly from post-treatment samples. Is the "malignant"
               signal partly a sample/timepoint shortcut? Re-test using diagnosis (D0) cells only.
  T3 same-biology assumption: scVI assumes the same biology in every batch. Malignant cells violate
               this, so their own patient-mixing after correction is reported vs normal cells
               (from global_metrics.csv; summarised here)."""
import glob, os, re, numpy as np, pandas as pd, scanpy as sc
from scipy.stats import wilcoxon
from sklearn.linear_model import LinearRegression, LogisticRegression
from sklearn.model_selection import RepeatedStratifiedKFold, cross_val_score
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler
import os, sys; sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))  # scripts/ holds common.py
from common import *

o = sc.read_h5ad(COHORT, backed="r").obs.copy()
pairs = pd.read_csv(f"{RES}/pairs.csv")
clf = lambda: make_pipeline(StandardScaler(), LogisticRegression(max_iter=2000, class_weight="balanced"))
depth = np.c_[np.log1p(o.TranscriptomeUMIs.astype(float)), np.log1p(o.NumberOfGenes.astype(float))]
post = (o.day.fillna(0) > 0).astype(int).values

def cv_auc(Z, y):
    k = int(min(5, y.sum(), (1 - y).sum()))
    return cross_val_score(clf(), Z, y, cv=RepeatedStratifiedKFold(n_splits=k, n_repeats=3, random_state=0),
                           scoring="roc_auc").mean()

# embedding-independent descriptors per pair
desc = []
for _, p in pairs.iterrows():
    m = (o.pair == p.pair).values; y = o.malignant.values[m]
    d0 = m & (o.day == 0).values
    desc.append(dict(pair=p.pair, auroc_depth_only=cv_auc(depth[m], y),
                     auroc_timepoint_only=cv_auc(post[m][:, None].astype(float), y) if post[m].std() > 0 else 0.5,
                     frac_post_malignant=post[m][y == 1].mean(), frac_post_normal=post[m][y == 0].mean(),
                     d0_n_mal=int(o.malignant.values[d0].sum()), d0_n_norm=int((1 - o.malignant.values[d0]).sum())))
desc = pd.DataFrame(desc); desc.to_csv(f"{RES}/confound_descriptors.csv", index=False)
print(desc.round(3).to_string(index=False))

rows = []
for f in sorted(glob.glob(f"{LAT}/*.npy")):
    emb, seed = re.match(r"(.+)_seed(\d+)\.npy", os.path.basename(f)).groups()
    Z = np.load(f)
    for _, p in pairs.iterrows():
        m = (o.pair == p.pair).values; y = o.malignant.values[m]
        Zr = Z[m] - LinearRegression().fit(depth[m], Z[m]).predict(depth[m])     # depth regressed out within pair
        rows.append(dict(embedding=emb, seed=int(seed), pair=p.pair, metric="auroc_depth_resid", value=cv_auc(Zr, y)))
        d0 = m & (o.day == 0).values; y0 = o.malignant.values[d0]
        if y0.sum() >= 10 and (1 - y0).sum() >= 10:
            rows.append(dict(embedding=emb, seed=int(seed), pair=p.pair, metric="auroc_d0_only", value=cv_auc(Z[d0], y0)))
    print(emb, seed, flush=True)
r = pd.DataFrame(rows); r.to_csv(f"{RES}/confound_metrics.csv", index=False)

base = pd.read_csv(f"{RES}/pair_metrics.csv"); base = base[base.metric == "auroc"]
allr = pd.concat([base[["embedding", "seed", "pair", "metric", "value"]], r])
m = allr.groupby(["metric", "embedding", "pair"]).value.mean().reset_index()
out = []
for met in ["auroc", "auroc_depth_resid", "auroc_d0_only"]:
    w = m[m.metric == met].pivot(index="pair", columns="embedding", values="value")
    for a_, b_ in [("scvi_patient", "scvi_nobatch"), ("scvi_sample", "scvi_nobatch"), ("scvi_nobatch", "pca10")]:
        if a_ not in w or b_ not in w: continue
        d = (w[a_] - w[b_]).dropna(); pat = d.groupby(d.index.str.split("|").str[0]).mean()
        out.append(dict(metric=met, comparison=f"{a_} - {b_}", n_pairs=len(d), n_patients=len(pat),
                        median_a=w[a_].median(), median_b=w[b_].median(), median_delta=d.median(),
                        p_patient=wilcoxon(pat).pvalue if len(pat) > 5 else np.nan))
out = pd.DataFrame(out).round(4); out.to_csv(f"{RES}/confound_tests.csv", index=False); print(out.to_string(index=False))
