"""Merge GSE116256 per-sample dem (UMI counts) + anno files into one h5ad."""
import glob, re, os
import numpy as np, pandas as pd, scipy.sparse as sp, anndata as ad

RAW = "/project2/sli68423_1316/users/yueshan/fproject/data/raw"
OUT = "/project2/sli68423_1316/users/yueshan/fproject/data/vangalen2019.h5ad"

adatas = []
for dem in sorted(glob.glob(f"{RAW}/*.dem.txt.gz")):
    sample = re.sub(r"^GSM\d+_|\.dem\.txt\.gz$", "", os.path.basename(dem))
    anno = glob.glob(f"{RAW}/*_{sample}.anno.txt.gz")[0]
    X = pd.read_csv(dem, sep="\t", index_col=0)
    obs = pd.read_csv(anno, sep="\t", index_col=0)
    common = X.columns.intersection(obs.index)
    a = ad.AnnData(sp.csr_matrix(X[common].T.values.astype(np.float32)),
                   obs=obs.loc[common].copy(), var=pd.DataFrame(index=X.index))
    a.obs["sample"] = sample
    print(sample, X.shape[1], len(obs), len(common), flush=True)
    adatas.append(a)

adata = ad.concat(adatas, join="outer", fill_value=0)
adata.var_names_make_unique()
o = adata.obs
o["patient"] = o["sample"].str.replace(r"-D\d+$", "", regex=True).str.replace(r"^BM5-.*", "BM5", regex=True)
o["day"] = o["sample"].str.extract(r"-D(\d+)$")[0].astype(float)
o["group"] = np.select([o.patient.str.startswith("AML"), o.patient.str.startswith("BM")],
                       ["AML", "healthy"], "cell_line")
for c in o.columns:
    if o[c].dtype == object:
        o[c] = o[c].astype(str)
print(adata)
adata.write_h5ad(OUT, compression="gzip")
