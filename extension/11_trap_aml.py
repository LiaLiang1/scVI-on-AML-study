"""Trap: integration scores trade batch removal against biology. Score every AML embedding with BOTH scIB
metric families (batch = patient), and score bio-conservation twice:
  celltype labels : the 20 cell types a benchmark would use (GMP and GMP-like are the same label)
  state labels    : the original CellType, which splits each myeloid type into normal vs malignant ("-like")
A method can look good on celltype labels while erasing the malignant/normal state difference.
usage: python 11_trap_aml.py <embedding_file_stem ...>   e.g. pca10_seed0 scvi_patient_seed3"""
import os, sys, warnings, numpy as np, pandas as pd, scanpy as sc
sys.path.insert(0, "/project2/sli68423_1316/users/yueshan/fproject/pylib")
warnings.filterwarnings("ignore")
import scib
import os, sys; sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))  # scripts/ holds common.py
from common import COHORT, LAT, RES

OUT = f"{RES}/trap"; os.makedirs(OUT, exist_ok=True)
pre = sc.read_h5ad(COHORT)                     # log-normalised HVG expression = the unintegrated reference
pre.obs["celltype"] = pre.obs.lineage.astype(str).astype("category")
pre.obs["state"] = pre.obs.CellType.astype(str).astype("category")
pre.obs["patient"] = pre.obs.patient.astype(str).astype("category")

for stem in sys.argv[1:]:
    post = pre.copy(); post.obsm["X_emb"] = np.load(f"{LAT}/{stem}.npy")
    full = scib.me.metrics(pre, post, batch_key="patient", label_key="celltype", embed="X_emb", type_="embed",
                           ari_=True, nmi_=True, silhouette_=True, pcr_=True, graph_conn_=True,
                           ilisi_=True, clisi_=True, isolated_labels_f1_=False, isolated_labels_asw_=False,
                           kBET_=False, cell_cycle_=False, hvg_score_=False, trajectory_=False, verbose=False).iloc[:, 0]
    st = scib.me.metrics(pre, post, batch_key="patient", label_key="state", embed="X_emb", type_="embed",
                         ari_=True, nmi_=True, silhouette_=True, clisi_=True, pcr_=False, graph_conn_=False,
                         ilisi_=False, kBET_=False, verbose=False).iloc[:, 0]
    row = {f"celltype:{k}": v for k, v in full.dropna().items()}
    row.update({f"state:{k}": st[k] for k in ["NMI_cluster/label", "ARI_cluster/label", "ASW_label", "cLISI"]})
    pd.Series(row, name=stem).to_csv(f"{OUT}/{stem}.csv")
    print(stem, {k: round(v, 3) for k, v in row.items()}, flush=True)
