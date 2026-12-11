"""Label check by differential expression (written report, section 3).
1. Cell types: Wilcoxon one-vs-rest per author cell type (15 lineages), top genes; position of 2 canonical markers per type.
2. Malignant vs normal: within each of the 6 myeloid types, malignant vs normal cells of AML patients plus healthy donors;
   pooled malignant vs normal myeloid cells as a summary."""
import anndata as ad, pandas as pd, numpy as np, scanpy as sc
import os, sys; sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))  # scripts/ holds common.py
from common import *
c = ad.read_h5ad(COHORT, backed="r").obs.copy()
f = ad.read_h5ad(RAW_H5AD)[c.index].copy(); f.obs = c
sc.pp.filter_genes(f, min_cells=20); sc.pp.normalize_total(f, target_sum=1e4); sc.pp.log1p(f)
f.obs["lineage"] = f.obs.lineage.astype(str).astype("category")
M = {"T": ["CD3E", "CD3D"], "CTL": ["CD8A", "GZMK"], "NK": ["NKG7", "GNLY"], "B": ["MS4A1", "CD79A"], "Plasma": ["JCHAIN", "MZB1"],
     "ProB": ["VPREB1", "DNTT"], "Mono": ["CD14", "S100A9"], "ProMono": ["LYZ", "MPO"], "cDC": ["FCER1A", "CLEC10A"],
     "pDC": ["LILRA4", "IRF7"], "GMP": ["MPO", "ELANE"], "HSC": ["CD34", "AVP"], "Prog": ["CD34", "SPINK2"],
     "earlyEry": ["GATA1", "KLF1"], "lateEry": ["HBB", "HBA1"]}
sc.tl.rank_genes_groups(f, "lineage", method="wilcoxon", n_genes=f.n_vars)
rows = []
for l, ms in M.items():
    d = sc.get.rank_genes_groups_df(f, l); top = d.names.head(10).tolist()
    for m in ms:
        r = int(np.where(d.names.values == m)[0][0]) + 1
        rows.append((l, m, r, float(d.pvals_adj.values[r - 1]), float(d.logfoldchanges.values[r - 1]), " ".join(top)))
out = pd.DataFrame(rows, columns=["lineage", "marker", "deg_rank", "padj", "log2fc", "top10"])
pd.set_option("display.width", 250); pd.set_option("display.max_colwidth", 120)
print(out.to_string(index=False)); out.to_csv(f"{RES}/label_check_deg_celltype.csv", index=False)
print("n genes tested", f.n_vars, "| markers in top 20:", (out.deg_rank <= 20).sum(), "top 50:", (out.deg_rank <= 50).sum(),
      "top 100:", (out.deg_rank <= 100).sum(), "of", len(out), "| padj<0.05 & lfc>0:", ((out.padj < .05) & (out.log2fc > 0)).sum())
# malignant vs normal
m = f[f.obs.lineage.isin(MYELOID)].copy(); m.obs["cls"] = np.where(m.obs.malignant.astype(int) == 1, "malignant", "normal")
res = []
for l in MYELOID + ["all myeloid"]:
    s = m if l == "all myeloid" else m[m.obs.lineage == l].copy(); s.obs["cls"] = s.obs.cls.astype("category")
    sc.tl.rank_genes_groups(s, "cls", groups=["malignant"], reference="normal", method="wilcoxon", n_genes=s.n_vars)
    d = sc.get.rank_genes_groups_df(s, "malignant"); sig = d[d.pvals_adj < 0.05]
    res.append((l, (s.obs.cls == "malignant").sum(), (s.obs.cls == "normal").sum(), (sig.logfoldchanges > 0).sum(), (sig.logfoldchanges < 0).sum(),
                " ".join(d.names.head(15)), " ".join(d.names.tail(15)[::-1])))
    d.to_csv(f"{RES}/label_check_deg_malignant_{l.replace(' ', '_')}.csv", index=False)
r = pd.DataFrame(res, columns=["lineage", "n_mal", "n_norm", "n_up", "n_down", "top15_up", "top15_down"])
print(r.to_string(index=False)); r.to_csv(f"{RES}/label_check_deg_malignant.csv", index=False)
