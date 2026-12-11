# Scripts

Does patient-level batch correction in scVI erase the malignant vs normal distinction in AML (GSE116256)?

Number prefixes give the order in which the scripts were written and run. `common.py` holds the shared paths and
constants; every script that needs it adds this folder to its import path, so scripts can be run from any directory.

Run with `PYTHONNOUSERSITE=1 /project2/sli68423_1316/users/yueshan/envs/ith_pancan/bin/python <script>` on a compute node.

## reproduction/ (scIB pancreas positive control)

| Script | Purpose | Main output |
|---|---|---|
| `10_poscontrol_pancreas.py <seed>` | Train scVI with the scIB wrapper on the pancreas task and score NMI/ARI (seed -1 = unintegrated PCA) | `outputs/results/pancreas/` |
| `21_pancreas_composition_umap.py` | Cells per batch by cell type; UMAPs of unintegrated PCA vs scVI | fig20, fig21 |

## extension/ (AML extension question and confound checks)

| Script | Purpose | Main output |
|---|---|---|
| `01_build_adata.py` | Merge the GSE116256 count and annotation files | `data/vangalen2019.h5ad` |
| `02_eda.py` | Check that the dataset can answer the question | printed tables |
| `03_baseline.py` | Uncorrected within-patient malignant vs normal separability | early figures |
| `04_prep.py` | Build the cohort, select 2,000 HVGs, define testable pairs, PCA baseline | `data/cohort.h5ad`, `outputs/latents/pca*` |
| `05_train_scvi.py <config> <seed>` | Train one scVI model (no batch key, patient, sample) | `outputs/latents/` |
| `run_all_scvi.sh` | Run `05` for 3 configs x 5 seeds | `outputs/latents/` |
| `06_metrics.py` | Within-pair AUROC, leave-one-patient-out AUROC, kNN same-patient fraction | `outputs/results/` |
| `07_stats_figures.py` | Paired statistics across embeddings | fig1 to fig4 |
| `08_confounds.py` | Confound tests: sequencing depth, timepoint (diagnosis only) | `outputs/results/` |
| `11_trap_aml.py` | scIB metrics on cell-type labels and on malignant-aware states (the trap) | `outputs/results/` |
| `15_pca_replicates.py` | PCA replicates across seeds | `outputs/results/` |
| `17_composition_figure.py` | Cohort composition per patient | fig15, fig16 |
| `18_pca_mnn_umap.py` | PCA + MNN baseline and UMAP | fig17 |
| `19_umap_three.py` | UMAPs of PCA, control, test (slides) | fig18 |
| `20_all_metrics_dumbbell.py` | All scIB metrics, control to test | fig19 |
| `22_label_checks.py` | Label check: canonical marker ranks, genotype | `label_check_markers.csv`, `label_check_genotype.csv` |
| `26_label_deg.py` | Label check by differential expression (used in the report) | `label_check_deg_*.csv` |
| `23_umap_report.py` | Report UMAP, cell-type row (superseded by 25) | fig22 |
| `25_umap_report_patient.py` | Report Figure 2: malignant vs normal and patient rows | fig23 |

## report_and_slides/ (figures and documents that use both analyses)

| Script | Purpose | Main output |
|---|---|---|
| `12_control_trap_summary.py` | Summary of the pancreas control and the AML trap | fig5, fig6 |
| `13_slide_figures.py` | Slide figures, round 1 | fig7, fig8 |
| `14_slide_figures_v2.py` | Slide figures, round 2 | fig9 to fig12 |
| `16_slide_figures_v3.py` | Report Figure 1 (pancreas prediction interval) and Figure 3 (dumbbell) | fig13, fig14 |
| `09_report_pdf.py` | Build the long report | `REPORT.pdf` |
| `24_report_docx.py` | Build `REPORT_3page.docx` from `REPORT_3page.md`. Do not rerun: it overwrites the hand-edited Word file | `REPORT_3page.docx` |
| `27_report_v2.py` | Apply the revisions to the hand-edited Word file | `REPORT_3page_v2.docx` |
