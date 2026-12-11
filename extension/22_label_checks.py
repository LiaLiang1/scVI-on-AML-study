"""Label sanity checks for the AML cohort (reported in the written report, section 3).
1. Cell types vs canonical markers: for 2 markers per lineage, rank of the expected lineage by mean log-normalised expression.
2. Malignant calls vs genotype: share of genotyped cells (any mutant or wild-type transcript) with a mutant transcript."""
import anndata as ad, pandas as pd, numpy as np, scanpy as sc
import os, sys; sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))  # scripts/ holds common.py
from common import *
c = ad.read_h5ad(COHORT, backed="r").obs.copy()
mut = ~c.MutTranscripts.astype(str).isin(["nan", "", "None"]); wt = ~c.WtTranscripts.astype(str).isin(["nan", "", "None"])
c["geno"] = np.where(mut, "mut", np.where(wt, "wt_only", "none"))
c["cls"] = np.where(c.group == "healthy", "healthy donor", np.where(c.malignant == 1, "AML malignant", "AML normal"))
t = pd.crosstab(c.cls, c.geno); t["mut_frac_of_genotyped"] = (t["mut"] / (t["mut"] + t["wt_only"])).round(3)
print(t); t.to_csv(f"{RES}/label_check_genotype.csv")
f = ad.read_h5ad(RAW_H5AD)[c.index].copy(); sc.pp.normalize_total(f, target_sum=1e4); sc.pp.log1p(f)
M = {"T": ["CD3E", "CD3D"], "CTL": ["CD8A", "GZMK"], "NK": ["NKG7", "GNLY"], "B": ["MS4A1", "CD79A"], "Plasma": ["JCHAIN", "MZB1"],
     "ProB": ["VPREB1", "DNTT"], "Mono": ["CD14", "S100A9"], "ProMono": ["LYZ", "MPO"], "cDC": ["FCER1A", "CLEC10A"],
     "pDC": ["LILRA4", "IRF7"], "GMP": ["MPO", "ELANE"], "HSC": ["CD34", "AVP"], "Prog": ["CD34", "SPINK2"],
     "earlyEry": ["GATA1", "KLF1"], "lateEry": ["HBB", "HBA1"]}
genes = list(dict.fromkeys(g for v in M.values() for g in v)); X = f[:, genes].X; X = X.toarray() if hasattr(X, "toarray") else X
mean = pd.DataFrame(X, columns=genes, index=f.obs_names).groupby(c.lineage.astype(str).values).mean()
out = pd.DataFrame([(l, g, int(mean[g].rank(ascending=False)[l]), mean[g].idxmax()) for l, gs in M.items() for g in gs],
                   columns=["lineage", "marker", "rank_of_15", "top_lineage"])
print(out.to_string(index=False), (out.rank_of_15 <= 2).sum(), (out.rank_of_15 == 1).sum(), len(out)); out.to_csv(f"{RES}/label_check_markers.csv", index=False)
