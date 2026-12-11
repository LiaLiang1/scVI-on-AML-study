"""fig15: cohort composition. One stacked bar per patient (total cells), split into normal (non-malignant) and
malignant cells; AML patients first (sorted by size), then the 5 healthy donors. * = patient has >=1 testable pair."""
import numpy as np, pandas as pd, anndata as ad, matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager as fm
import os, sys; sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))  # scripts/ holds common.py
from common import *

fm.fontManager.addfont(ARIAL); fm.fontManager.addfont(ARIAL_BOLD)
plt.rcParams.update({"font.family": fm.FontProperties(fname=ARIAL).get_name(), "font.size": 15,
                     "axes.spines.top": False, "axes.spines.right": False, "axes.edgecolor": "#8a8a85",
                     "axes.labelcolor": "#33332f", "xtick.color": "#33332f", "ytick.color": "#33332f"})
GREEN, SALMON, INK = "#A8D5A2", "#F08C7A", "#14213D"
o = ad.read_h5ad(COHORT, backed="r").obs
t = o.groupby("patient", observed=True).agg(total=("malignant", "size"), mal=("malignant", "sum"), group=("group", "first"))
t["norm"] = t.total - t.mal
tested = set(pd.read_csv(f"{RES}/pairs.csv").patient)
aml = t[t.group == "AML"].sort_values("total", ascending=False); hl = t[t.group == "healthy"].sort_values("total", ascending=False)
x = np.r_[np.arange(len(aml)), np.arange(len(hl)) + len(aml) + 0.8]; tt = pd.concat([aml, hl])
fig, ax = plt.subplots(figsize=(16, 6.2))
ax.bar(x, tt.norm, color=GREEN, width=0.75, label="normal (non-malignant) cells")
ax.bar(x, tt.mal, bottom=tt.norm, color=SALMON, width=0.75, label="malignant cells")
for xi, (p, r) in zip(x, tt.iterrows()):
    ax.text(xi, r.total + 80, f"{r.total:,}", ha="center", fontsize=11, color=INK)
ax.set_xticks(x); ax.set_xticklabels([f"{p}*" if p in tested else p for p in tt.index], rotation=55, ha="right", fontsize=13)
ax.set_xlim(-0.7, x[-1] + 0.7); ax.set_ylabel("Number of cells")
ymax = tt.total.max() * 1.12; ax.set_ylim(0, ymax)
ax.text(np.mean(x[:len(aml)]), ymax * 0.97, f"AML patients (n = {len(aml)})", ha="center", fontsize=15, color=INK, fontweight="bold")
ax.text(np.mean(x[len(aml):]), ymax * 0.97, f"Healthy donors (n = {len(hl)})", ha="center", fontsize=15, color=INK, fontweight="bold")
ax.axvline(len(aml) - 0.1, color="#c9c8c0", lw=1.2, ls="--")
ax.set_axisbelow(True)
ax.legend(frameon=False, fontsize=14, loc="upper right", bbox_to_anchor=(1, 0.9))
plt.tight_layout(); plt.savefig(f"{FIG}/fig15_composition.png", dpi=200); plt.close()
print(tt.to_string()); print("cells", int(tt.total.sum()), "malignant", int(tt.mal.sum()), "tested", sorted(tested))

# ---------- fig16: same, with the cells excluded from the cohort (authors' "unclear" calls, and unlabelled cells) ----------
f = ad.read_h5ad(f"{D}/data/vangalen2019.h5ad", backed="r").obs
f = f[f.patient.astype(str).isin(tt.index)]
lab = f.PredictionRefined.astype(str).replace({"nan": "unlabelled"})
ct = pd.crosstab(f.patient.astype(str), lab).reindex(tt.index).fillna(0)
for c in ["normal", "malignant", "unclear", "unlabelled"]:
    if c not in ct: ct[c] = 0
assert (ct.normal.values == tt.norm.values).all() and (ct.malignant.values == tt.mal.values).all()
GREY, LGREY = "#A9A9A9", "#DCDCDC"
fig, ax = plt.subplots(figsize=(16, 6.2)); bottom = np.zeros(len(ct))
for c, col, lb in [("normal", GREEN, "normal (non-malignant)"), ("malignant", SALMON, "malignant"),
                   ("unclear", GREY, "unclear (excluded)"), ("unlabelled", LGREY, "no label (excluded)")]:
    if ct[c].sum() == 0: continue
    ax.bar(x, ct[c], bottom=bottom, color=col, width=0.75, label=lb); bottom += ct[c].values
for xi, (p, r) in zip(x, ct.iterrows()):
    ax.text(xi, r.sum() + 80, f"{int(r.sum()):,}", ha="center", fontsize=11, color=INK)
ax.set_xticks(x); ax.set_xticklabels([f"{p}*" if p in tested else p for p in ct.index], rotation=55, ha="right", fontsize=13)
ax.set_xlim(-0.7, x[-1] + 0.7); ax.set_ylabel("Number of cells")
ymax = ct.sum(1).max() * 1.12; ax.set_ylim(0, ymax)
ax.text(np.mean(x[:len(aml)]), ymax * 0.97, f"AML patients (n = {len(aml)})", ha="center", fontsize=15, color=INK, fontweight="bold")
ax.text(np.mean(x[len(aml):]), ymax * 0.97, f"Healthy donors (n = {len(hl)})", ha="center", fontsize=15, color=INK, fontweight="bold")
ax.axvline(len(aml) - 0.1, color="#c9c8c0", lw=1.2, ls="--")
ax.set_axisbelow(True)
ax.legend(frameon=False, fontsize=14, loc="upper right", bbox_to_anchor=(1, 0.9))
plt.tight_layout(); plt.savefig(f"{FIG}/fig16_composition_with_unclear.png", dpi=200); plt.close()
print(ct.astype(int).to_string())
