"""Score every embedding in outputs/latents on:
  per pair : malignant-vs-normal CV AUROC (+ shuffled null), leave-one-patient-out transfer AUROC,
             standardized centroid separation, genotype (mut+ vs normal) AUROC
  control  : cycling-vs-noncycling AUROC within (pair, malignant status) groups
  global   : kNN same-patient fraction (normal / malignant), lineage kNN accuracy on normal cells"""
import glob, os, re, numpy as np, pandas as pd, scanpy as sc
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import RepeatedStratifiedKFold, StratifiedKFold, cross_val_score
from sklearn.neighbors import NearestNeighbors
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler
import os, sys; sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))  # scripts/ holds common.py
from common import *

o = sc.read_h5ad(COHORT, backed="r").obs.copy()
pairs = pd.read_csv(f"{RES}/pairs.csv")
clf = lambda: make_pipeline(StandardScaler(), LogisticRegression(max_iter=2000, class_weight="balanced"))
rng = np.random.default_rng(0)

def cv_auc(Z, y, n_rep=3):
    k = int(min(5, y.sum(), (1 - y).sum()))
    cv = RepeatedStratifiedKFold(n_splits=k, n_repeats=n_rep, random_state=0)
    return cross_val_score(clf(), Z, y, cv=cv, scoring="roc_auc").mean()

def separation(Zm, Zn):
    spread = np.sqrt((Zm.var(0).sum() + Zn.var(0).sum()) / 2)
    return np.linalg.norm(Zm.mean(0) - Zn.mean(0)) / spread

def score(Z, emb, seed):
    rows, glob_rows = [], []
    add = lambda pair, metric, v, n=None: rows.append(dict(embedding=emb, seed=seed, pair=pair, metric=metric, value=v, n=n))
    aml_mye = (o.group == "AML").values & o.lineage.isin(MYELOID).values
    for _, p in pairs.iterrows():
        m = (o.pair == p.pair).values
        y = o.malignant.values[m]
        add(p.pair, "auroc", cv_auc(Z[m], y))
        add(p.pair, "auroc_null", cv_auc(Z[m], rng.permutation(y), n_rep=1))
        add(p.pair, "separation", separation(Z[m][y == 1], Z[m][y == 0]))
        tr = aml_mye & (o.lineage == p.lineage).values & (o.patient != p.patient).values
        f = clf().fit(Z[tr], o.malignant.values[tr])
        add(p.pair, "auroc_lopo", roc_auc_score(y, f.predict_proba(Z[m])[:, 1]))
        g = m & (((o.malignant == 1) & (o.mut_pos == 1)) | (o.malignant == 0)).values
        yg = o.mut_pos.values[g]
        if yg.sum() >= 10:
            add(p.pair, "auroc_genotype", cv_auc(Z[g], yg), int(yg.sum()))
        for st in (0, 1):
            c = m & (o.malignant == st).values
            yc = o.cycling.values[c]
            if yc.sum() >= 15 and (1 - yc).sum() >= 15:
                add(f"{p.pair}|{'mal' if st else 'norm'}", "auroc_cycling", cv_auc(Z[c], yc), int(yc.sum()))

    _, ind = NearestNeighbors(n_neighbors=31).fit(Z).kneighbors(Z)
    nb = ind[:, 1:]
    pat, lin = o.patient.values, o.lineage.values
    same_pat = (pat[nb] == pat[:, None]).mean(1)
    expected = o.patient.map(o.patient.value_counts(normalize=True)).astype(float).values
    lin_acc = (pd.DataFrame(lin[nb]).mode(axis=1)[0].values == lin)
    for name, sel in {"AML_normal": (o.group == "AML") & (o.malignant == 0),
                      "AML_malignant": o.malignant == 1, "healthy": o.group == "healthy"}.items():
        s = sel.values
        glob_rows.append(dict(embedding=emb, seed=seed, cells=name, same_patient=same_pat[s].mean(),
                              same_patient_expected=expected[s].mean(), lineage_knn_acc=lin_acc[s].mean()))
    return rows, glob_rows

R, G = [], []
for f in sorted(glob.glob(f"{LAT}/*.npy")):
    emb, seed = re.match(r"(.+)_seed(\d+)\.npy", os.path.basename(f)).groups()
    r, g = score(np.load(f), emb, int(seed)); R += r; G += g
    print(emb, seed, "median auroc %.3f" % np.median([x["value"] for x in r if x["metric"] == "auroc"]), flush=True)
pd.DataFrame(R).to_csv(f"{RES}/pair_metrics.csv", index=False)
pd.DataFrame(G).to_csv(f"{RES}/global_metrics.csv", index=False)
