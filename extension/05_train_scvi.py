"""Train one scVI model and save its latent mean.
usage: python 05_train_scvi.py <config> <seed>   config in common.SCVI_CONFIGS"""
import sys, time, numpy as np, scanpy as sc, scvi, torch
import os, sys; sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))  # scripts/ holds common.py
from common import *

cfg, seed = sys.argv[1], int(sys.argv[2])
torch.set_num_threads(int(__import__("os").environ.get("SLURM_CPUS_PER_TASK", 4)))
scvi.settings.seed = seed
a = sc.read_h5ad(COHORT)
scvi.model.SCVI.setup_anndata(a, layer="counts", batch_key=SCVI_CONFIGS[cfg])
m = scvi.model.SCVI(a, n_latent=N_LATENT)   # defaults otherwise: 1 hidden layer x 128, ZINB, gene-wise dispersion
t = time.time()
m.train(max_epochs=200, early_stopping=False, enable_progress_bar=False)
np.save(f"{LAT}/{cfg}_seed{seed}.npy", m.get_latent_representation())
h = m.history
print(f"{cfg} seed{seed}: {time.time()-t:.0f}s, final train ELBO {h['elbo_train'].iloc[-1, 0]:.1f}")
