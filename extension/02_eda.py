"""EDA: is GSE116256 suited to test whether patient-level scVI erases malignant vs normal within cell types?"""
import numpy as np, pandas as pd, scanpy as sc
pd.set_option("display.width", 220); pd.set_option("display.max_columns", 40); pd.set_option("display.max_rows", 200)
D = "/project2/sli68423_1316/users/yueshan/fproject"
a = sc.read_h5ad(f"{D}/data/vangalen2019.h5ad")
o = a.obs
X = a.X
print("integer counts:", np.allclose(X.data, np.round(X.data)), "max:", X.max())
print("UMIs/cell median by group:\n", o.groupby("group").TranscriptomeUMIs.median())
print("genes/cell median by group:\n", o.groupby("group").NumberOfGenes.median())

print("\n== PredictionRefined by group ==\n", pd.crosstab(o.group, o.PredictionRefined))
print("\n== CellType x PredictionRefined (all AML samples) ==")
print(pd.crosstab(o[o.group=="AML"].CellType, o[o.group=="AML"].PredictionRefined))

o["lineage"] = o.CellType.str.replace("-like", "", regex=False)
aml0 = o[(o.group=="AML") & (o.day==0)]
print("\n== Diagnosis (D0) samples: cells, malignant fraction ==")
t = aml0.groupby("patient").PredictionRefined.value_counts().unstack(fill_value=0)
t["frac_malig"] = (t.get("malignant",0)/t.sum(1)).round(2); print(t)

# The crux: same-patient, same-lineage malignant AND normal cells
mal_lin = ["HSC","Prog","GMP","ProMono","Mono","cDC"]
sub = aml0[aml0.lineage.isin(mal_lin) & aml0.PredictionRefined.isin(["malignant","normal"])]
ct = sub.groupby(["patient","lineage","PredictionRefined"]).size().unstack(fill_value=0)
print("\n== D0: per patient x lineage, malignant / normal counts (myeloid lineages with '-like' counterparts) ==")
print(ct.unstack("lineage", fill_value=0).astype(int))
for k in (10, 20):
    ok = ct[(ct.malignant>=k) & (ct.normal>=k)]
    print(f"\npatient-lineage pairs with >= {k} malignant AND >= {k} normal: {len(ok)}")
    print(ok)

# same using all timepoints (post-treatment samples add normal cells)
suba = o[(o.group=="AML") & o.lineage.isin(mal_lin) & o.PredictionRefined.isin(["malignant","normal"])]
cta = suba.groupby(["patient","lineage","PredictionRefined"]).size().unstack(fill_value=0)
print("\nall timepoints, pairs with >=20/20:", ((cta.malignant>=20)&(cta.normal>=20)).sum())
print(cta[(cta.malignant>=20)&(cta.normal>=20)])

# Genotype ground truth (independent of expression classifier)
g = o[o.group=="AML"].copy()
has = lambda c: g[c].astype(str).ne("nan")
g["geno"] = np.select([has("MutTranscripts"), has("WtTranscripts")], ["mut+", "wt-only"], "no_info")
print("\n== genotype read evidence vs PredictionRefined (AML) ==\n", pd.crosstab(g.geno, g.PredictionRefined))
print("\nper-patient genotyped cells:\n", pd.crosstab(g.patient, g.geno))

# Healthy BM composition
print("\n== healthy BM CellType ==\n", o[o.group=="healthy"].groupby("patient").CellType.value_counts().unstack(fill_value=0).T)
o[["lineage"]].to_csv(f"{D}/data/lineage.csv")
