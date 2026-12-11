"""Shared paths and constants for the scVI batch-correction experiment."""
D = "/project2/sli68423_1316/users/yueshan/fproject"
RAW_H5AD = f"{D}/data/vangalen2019.h5ad"
COHORT = f"{D}/data/cohort.h5ad"
LAT = f"{D}/outputs/latents"
RES = f"{D}/outputs/results"
FIG = f"{D}/outputs/figures"

MYELOID = ["HSC", "Prog", "GMP", "ProMono", "Mono", "cDC"]  # lineages with a malignant "-like" counterpart
MIN_PER_CLASS = 20   # cells per class for a testable patient x lineage pair
N_HVG = 2000
N_LATENT = 10
SEEDS = [0, 1, 2, 3, 4]
SCVI_CONFIGS = {"scvi_nobatch": None, "scvi_patient": "patient", "scvi_sample": "sample"}
ARIAL = "/apps/generic/arcgis/server/fonts/ARIALUNI.TTF"            # Arial (Unicode MS); no system Arial on CARC
ARIAL_BOLD = "/apps/generic/arcgis/server/fonts/ArialUnicode-Bold.ttf"
