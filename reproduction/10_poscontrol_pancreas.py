"""Positive control: reproduce scIB's scVI result on the pancreas task (unscaled, HVG, embedding).
Reference (scib-reproducibility data/metrics.csv, row /pancreas/metrics/unscaled/hvg/scvi_embed):
NMI 0.9145, ARI 0.9492. Uses scib's own HVG selection, scVI wrapper and metrics function.
usage: python 10_poscontrol_pancreas.py <seed>      (seed -1 = unintegrated PCA baseline)"""
import os, sys, time, warnings, numpy as np, pandas as pd, scanpy as sc
sys.path.insert(0, "/project2/sli68423_1316/users/yueshan/fproject/pylib")
warnings.filterwarnings("ignore")
import scib, scvi, torch
import os, sys; sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))  # scripts/ holds common.py
from common import D, RES

seed = int(sys.argv[1])
torch.set_num_threads(int(os.environ.get("SLURM_CPUS_PER_TASK", 4)))
OUT = f"{RES}/pancreas"; os.makedirs(OUT, exist_ok=True)
a = sc.read_h5ad(f"{D}/data/scib/human_pancreas_norm_complexBatch.h5ad")   # X is log-normalised, counts in layers
hvg = scib.pp.hvg_batch(a.copy(), batch_key="tech", target_genes=2000, adataOut=False)
pre = a[:, hvg].copy()

t = time.time()
if seed < 0:
    post = pre.copy()
    sc.pp.pca(post, n_comps=50); post.obsm["X_emb"] = post.obsm["X_pca"]
    name = "unintegrated_pca"
else:
    scvi.settings.seed = seed
    post = scib.ig.scvi(a.copy(), batch="tech", hvg=hvg)                 # n_latent 30, 2 layers, NB, default epochs
    post = post[:, hvg].copy()
    name = f"scvi_seed{seed}"
    np.save(f"{OUT}/{name}_emb.npy", post.obsm["X_emb"])
t_fit = time.time() - t

m = scib.me.metrics(pre, post, batch_key="tech", label_key="celltype", embed="X_emb", type_="embed",
                    ari_=True, nmi_=True, silhouette_=True, pcr_=True, cell_cycle_=True, organism="human",
                    isolated_labels_f1_=True, isolated_labels_asw_=True, graph_conn_=True,
                    ilisi_=True, clisi_=True, kBET_=False, hvg_score_=False, trajectory_=False, verbose=False)
m = m.iloc[:, 0].rename(name)
m.to_csv(f"{OUT}/{name}_metrics.csv")
print(name, f"fit {t_fit:.0f}s", m.dropna().round(4).to_dict(), flush=True)
