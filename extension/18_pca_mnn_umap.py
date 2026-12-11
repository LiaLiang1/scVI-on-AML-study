"""PCA followed by mutual nearest neighbours (MNN), the baseline scVI was compared with in Lopez et al. 2018 (Fig. 2).
MNN is applied in the 10-PC space (same PCA as the pca10 baseline), batch = patient, in the style of batchelor's
fastMNN: batches merged one at a time (largest first); MNN pairs (k = 20) between the merged reference and the new
batch; each pair gives a correction vector; every cell of the new batch is moved by a Gaussian-kernel average of the
vectors of nearby MNN cells. (mnnpy, the Python port, does not import with current numba, so this is reimplemented.)
Outputs: outputs/latents/pca10_mnn_seed0.npy, fig17_umap_pca_mnn.png, and a kNN same-patient mixing check."""
import numpy as np, pandas as pd, scanpy as sc, matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager as fm
from sklearn.neighbors import NearestNeighbors
import os, sys; sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))  # scripts/ holds common.py
from common import *

K, K_SMOOTH = 20, 20


def mnn_merge(X, batch):
    X = X.copy(); b = np.asarray(batch)
    order = pd.Series(b).value_counts().index.tolist()          # largest batch first
    ref = b == order[0]
    for name in order[1:]:
        new = b == name
        R, B = X[ref], X[new]
        k1, k2 = min(K, len(R)), min(K, len(B))
        nb_r = NearestNeighbors(n_neighbors=k1).fit(R).kneighbors(B, return_distance=False)  # B -> R
        nb_b = NearestNeighbors(n_neighbors=k2).fit(B).kneighbors(R, return_distance=False)  # R -> B
        r_has = [set(row) for row in nb_b]
        pairs = [(i, j) for i in range(len(B)) for j in nb_r[i] if i in r_has[j]]
        if not pairs:
            print(f"  {name}: no MNN pairs, left uncorrected"); ref |= new; continue
        p = np.array(pairs)
        vec = R[p[:, 1]] - B[p[:, 0]]
        mnn_cells, inv = np.unique(p[:, 0], return_inverse=True)
        v_cell = np.zeros((len(mnn_cells), X.shape[1])); np.add.at(v_cell, inv, vec)
        v_cell /= np.bincount(inv)[:, None]
        ks = min(K_SMOOTH, len(mnn_cells))
        d, idx = NearestNeighbors(n_neighbors=ks).fit(B[mnn_cells]).kneighbors(B)
        sigma = np.median(d[:, -1]) + 1e-12
        w = np.exp(-(d ** 2) / (2 * sigma ** 2)); w /= w.sum(1, keepdims=True)
        X[new] = B + (w[:, :, None] * v_cell[idx]).sum(1)
        print(f"  {name}: {new.sum()} cells, {len(p)} MNN pairs, {len(mnn_cells)} MNN cells")
        ref |= new
    return X


def same_patient_frac(Z, pat, k=15):
    idx = NearestNeighbors(n_neighbors=k + 1).fit(Z).kneighbors(Z, return_distance=False)[:, 1:]
    return (pat[idx] == pat[:, None]).mean()


def same_state_frac_within_patient(Z, pat, mal, k=15):
    """for each patient with both states: kNN (within that patient) share with the same malignant/normal label"""
    out = []
    for p_ in np.unique(pat):
        m = pat == p_
        if m.sum() < 50 or mal[m].min() == mal[m].max(): continue
        idx = NearestNeighbors(n_neighbors=k + 1).fit(Z[m]).kneighbors(Z[m], return_distance=False)[:, 1:]
        out.append((mal[m][idx] == mal[m][:, None]).mean())
    return np.mean(out)


if __name__ == "__main__":
    a = sc.read_h5ad(COHORT); o = a.obs
    pat = o.patient.astype(str).values; mal = o.malignant.astype(int).values
    X = np.load(f"{LAT}/pca10_seed0.npy")[:, :10]
    print("MNN merge (batch = patient):")
    Xm = mnn_merge(X, pat)
    np.save(f"{LAT}/pca10_mnn_seed0.npy", Xm)

    rows = []
    for name, Z in [("PCA, no correction", X), ("PCA + MNN, batch = patient", Xm),
                    ("scVI, no batch key", np.load(f"{LAT}/scvi_nobatch_seed0.npy")),
                    ("scVI, batch = patient", np.load(f"{LAT}/scvi_patient_seed0.npy"))]:
        rows.append({"embedding": name, "kNN same patient": same_patient_frac(Z, pat),
                     "kNN same state, within patient": same_state_frac_within_patient(Z, pat, mal)})
    chk = pd.DataFrame(rows).round(3); print(chk.to_string(index=False))
    chk.to_csv(f"{RES}/pca_mnn_knn_check.csv", index=False)

    # ---- fig17: same layout and colours as fig8, PCA vs PCA + MNN ----
    fm.fontManager.addfont(ARIAL)
    plt.rcParams.update({"font.family": fm.FontProperties(fname=ARIAL).get_name(), "font.size": 13})
    BLUE, ORANGE, GREY, INK = "#2a78d6", "#eb6834", "#c9c8c0", "#14213D"
    top = ["AML328", "AML707B", "AML556"]
    pat_c = pd.Series(pat).map(dict(zip(top, [BLUE, ORANGE, "#1baf7a"]))).fillna(GREY).values
    st_c = np.where(mal == 1, ORANGE, BLUE)
    order = np.random.default_rng(0).permutation(a.n_obs)
    fig, ax = plt.subplots(2, 2, figsize=(11, 9.6))
    for i, (Z, name) in enumerate([(X, "PCA, no correction"), (Xm, "PCA + MNN, batch = patient")]):
        a.obsm["Z"] = Z
        sc.pp.neighbors(a, use_rep="Z", n_neighbors=15); sc.tl.umap(a, random_state=0); U = a.obsm["X_umap"][order]
        g = pat_c[order] == GREY
        ax[0, i].scatter(*U[g].T, c=GREY, s=1, lw=0, rasterized=True)
        ax[0, i].scatter(*U[~g].T, c=pat_c[order][~g], s=1.5, lw=0, rasterized=True)
        ax[1, i].scatter(*U.T, c=st_c[order], s=1, lw=0, rasterized=True)
        ax[0, i].set_title(name, fontsize=16, color=INK)
        for r in (0, 1):
            ax[r, i].set_xticks([]); ax[r, i].set_yticks([])
            for s in ax[r, i].spines.values(): s.set_visible(False)
    ax[0, 0].set_ylabel("coloured by patient", fontsize=14); ax[1, 0].set_ylabel("malignant vs normal", fontsize=14)
    h1 = [plt.Line2D([], [], marker="o", ls="", color=c, ms=7, label=l) for l, c in
          [("AML328", BLUE), ("AML707B", ORANGE), ("AML556", "#1baf7a"), ("other patients / healthy", GREY)]]
    h2 = [plt.Line2D([], [], marker="o", ls="", color=c, ms=7, label=l) for l, c in [("malignant", ORANGE), ("normal", BLUE)]]
    ax[0, 1].legend(handles=h1, frameon=False, fontsize=11, loc="center left", bbox_to_anchor=(1, 0.5))
    ax[1, 1].legend(handles=h2, frameon=False, fontsize=11, loc="center left", bbox_to_anchor=(1, 0.5))
    plt.tight_layout(); plt.savefig(f"{FIG}/fig17_umap_pca_mnn.png", dpi=170); plt.close()
    print("fig17 written")
