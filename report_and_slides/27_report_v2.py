"""Revise the user's hand-edited REPORT_3page.docx into REPORT_3page_v2.docx (original left untouched):
add Figure 1 (pancreas reproduction, fig13), swap the UMAP for fig23 as Figure 2, reword the label check as a
differential-expression check (scripts/26), apply grammar fixes. Then estimate pages with reportlab (same metrics)."""
import sys, copy
sys.path.insert(0, "/project2/sli68423_1316/users/yueshan/fproject/pylib"); sys.path.insert(0, "/project2/sli68423_1316/users/yueshan/bm_pilot/pylib")
from docx import Document
from docx.shared import Inches, Pt
from docx.text.paragraph import Paragraph as DP
from docx.oxml.ns import qn
import os, sys; sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))  # scripts/ holds common.py
from common import D, FIG, ARIAL, ARIAL_BOLD
W1, W2, W3 = 4.2, 6.0, 5.2
d = Document(f"{D}/REPORT_3page.docx"); P = d.paragraphs
def settext(p, t):
    for r in p.runs[1:]: r._r.getparent().remove(r._r)
    p.runs[0].text = t
T = {}
T[2] = ("scVI is a variational autoencoder that models single-cell RNA counts with a zero-inflated negative binomial likelihood and learns a low-dimensional embedding of each cell (Lopez et al., 2018). Given a batch label, it produces an embedding from which batch differences are removed. Lopez et al. demonstrated that scVI can remove the batch effect when merging two technical batches of healthy mouse retina (bipolar cells) while maintaining clear cell-type separation, but they did not evaluate batch mixing and biological conservation when the batches also differ in biology, for example healthy and diseased individuals.\n\n"
        "My extension question asks whether scVI erases the difference between malignant and normal cells of the same cell type in acute myeloid leukemia (AML) when the batch label is the patient. The question matters because scVI's correction assumes that the same biological signal is present across batches (Lopez et al., 2018). In AML that assumption fails because each patient's tumor has its own expression program (van Galen et al., 2019). A model told to remove patient differences may remove tumor signal with them, and standard integration scores would not flag the loss.")
T[4] = ("To confirm that scVI was set up correctly for the extension experiment, I tested whether my scVI pipeline could reproduce the scIB benchmark results on the human pancreas task (data from Figshare, DOI 10.6084/m9.figshare.12420968). The target is the pair of scores that the scIB benchmark released for the scVI embedding in the scib-reproducibility repository: NMI 0.9145 and ARI 0.9492 (Luecken et al., 2022). The dataset contains 16,382 cells of 14 cell types in 9 batches from 6 studies, where a batch is a study and its sequencing technology (the four donors of the inDrop study count as four batches). I used scib 1.1.5 for gene selection, the scVI wrapper and the metrics.")
T[5] = ("Because variational inference is stochastic, I repeated the reproduction with 10 random seeds and asked whether the NMI and ARI values reported by scIB fall within the 95% prediction interval of my runs (Figure 1). The mean NMI is 0.9116 with a 95% prediction interval of 0.9045 to 0.9186, and the mean ARI is 0.9460 with an interval of 0.9376 to 0.9544. Both intervals include the scIB values, which means the reproduction target is met. I used a prediction interval because scIB published one training run, so the fair test is whether a single run of my pipeline could give their number.")
T[7] = ("I used GSE116256, the dataset of van Galen et al. (2019), to examine my extension question: does patient-level correction erase the malignant versus normal distinction in AML? After excluding the cell lines and the cells the authors labeled \"unclear\" or left unlabeled, the cohort has 36,494 cells: 29,579 cells from 16 AML patients (13,489 malignant and 16,090 normal) and 6,915 normal cells from 5 healthy donors. The labels are the authors' classifier calls: 15 cell types, of which 6 myeloid types also have a malignant form, giving 21 states, for example GMP and GMP-like.\n\n"
        "To check these labels, I tested whether the differentially expressed genes of each group are the expected ones (Wilcoxon rank-sum test on 17,996 genes). For the cell types, all 30 canonical markers (two per type) are significantly higher in their expected type, 25 of them rank in its top 100 genes, and the top-ranked gene is a textbook marker in six types, for example GNLY in NK cells, MS4A1 in B cells and HBB in late erythroid cells. For malignant versus normal myeloid cells, known AML-associated genes such as FLT3, CD99, HOXA9 and CD96 are significantly higher in malignant cells (ranks 16 to 45), but the top of the list is dominated by ribosomal and HLA genes, so this check supports the malignant calls without proving them.\n\n"
        "I compared scVI with patient-level batch correction (test) against scVI with no batch key (control) and principal component analysis (PCA) with no batch correction (baseline). All three use the same 2,000 highly variable genes and 10 dimensions for consistency. Each scVI configuration was trained with 5 seeds; PCA is deterministic. Following scIB, I report iLISI to evaluate batch removal and cLISI to evaluate bio-conservation. scIB scales both metrics to the range 0 to 1, with higher scores indicating better performance.\n\n"
        "Figure 2 shows UMAPs of the baseline, control and test embeddings from left to right. In the control, malignant cells form islands that are separate from normal cells and largely separate by patient. In the test, the three largest patients overlap and malignant and normal cells are heavily mixed in the top island, which suggests that patient correction attenuates the malignant versus normal signal. The PCA baseline also shows overlap in two dimensions, but its scores below do not indicate a loss, so the UMAPs serve only as an illustration.")
SCORES = ("The scIB scores support this reading for the test (Figure 3). Values are the mean ± SD over 5 seeds, and each change is given with the 95% confidence interval of the difference between test and control. iLISI, which measures batch removal, rises from 0.029 ± 0.002 in the control to 0.123 ± 0.002 in the test (+0.094, 95% CI +0.091 to +0.097), against 0.072 for PCA. Cell-type cLISI, which measures conservation of cell types, falls from 0.965 ± 0.002 to 0.956 ± 0.001 (−0.009, 95% CI −0.012 to −0.006), against 0.967 for PCA. Malignant-aware cLISI, which measures conservation of the malignant versus normal signal, falls from 0.968 ± 0.001 to 0.948 ± 0.001 (−0.020, 95% CI −0.021 to −0.018), which is below the PCA value of 0.964. Patients therefore mix much better, cell types are largely kept, and the loss on the malignant versus normal distinction is about twice the loss on cell types.")
for i, t in T.items(): settext(P[i], t)
REP = {10: [("AUROC falls in 6 of the 9 patients (Wilcoxon signed-rank p = 0.098), and no patient", "AUROC falls in 6 of the 9 patients, but the patient-level test is not statistically significant (Wilcoxon signed-rank p = 0.098), and no patient")],
       12: [("generalises", "generalizes"), ("tumour", "tumor"), (" vs ", " versus ")], 13: [("We tested", "I tested"), ("We also tested", "I also tested")],
       14: [("tumour", "tumor")]}
for i, subs in REP.items():
    t = P[i].text
    for a, b in subs: assert a in t, (i, a); t = t.replace(a, b)
    settext(P[i], t)
settext(P[15], "Several limits remain. The malignant calls come from the authors' expression-based classifier; the differential expression check supports them but cannot verify individual cells. The pancreas control used scIB's scVI settings of 30 latent dimensions and 2 layers, whereas the AML models used 10 dimensions and 1 layer, so the control validates the metric pipeline and not the exact AML model. Hyperparameters were not varied, and ambient RNA and doublets were not removed.")
settext(P[17], "5. References"); settext(P[11], "4. Interpretation and Limits")
R = P[18].runs; assert R[14].text.startswith("van Galen P")
R[14].text = "van Galen, P., Hovestadt, V., Wadsworth II, M.H. et al. "; R[15].text = ""
R[16].text = "Single-cell RNA-seq reveals AML hierarchies relevant to disease progression and immunity"
R[19].text = " 176, 1265–1281.e24 (2019). https://doi.org/10.1016/j.cell.2019.01.031"
# Figure 2: swap image, caption
pic_p, cap = P[8], P[9]
rid = pic_p._p.xpath(".//a:blip/@r:embed")[0]
for r in pic_p.runs: r._r.getparent().remove(r._r)
d.part.drop_rel(rid)
pic_p.add_run().add_picture(f"{FIG}/fig23_umap_report_patient.png", width=Inches(W2))
cap.runs[0].text = "Figure 2."
cap.runs[1].text = " UMAPs of the 36,494 cells in the three embeddings (one seed): PCA baseline, scVI with no batch key, and scVI with batch = patient. Top row: malignant (orange) and normal (blue) cells. Bottom row: the three patients with the most cells in color and all other cells in gray. Without patient correction, each patient's malignant cells form separate islands. With it, the patients overlap and the malignant cells sit closer to normal cells."
# Figure 1: new picture + caption after the reproduction paragraph
cap1 = copy.deepcopy(cap._p); pic1 = copy.deepcopy(pic_p._p)
P[5]._p.addnext(pic1); pic1.addnext(cap1)
pp = DP(pic1, P[5]._parent)
for r in pp.runs: r._r.getparent().remove(r._r)
pp.add_run().add_picture(f"{FIG}/fig13_control_values.png", width=Inches(W1))
cc = DP(cap1, P[5]._parent); cc.runs[0].text = "Figure 1."
cc.runs[1].text = " Reproduction of the scIB pancreas scores. Each dot is one training run (seed), the unit of replication (n = 10). Open circles are the means and bars are the 95% prediction intervals for a single run. The dashed lines mark the values released by scIB, which fall inside both intervals."
# scores paragraph + Figure 3 between the Figure 2 caption and the classifier paragraph
sc_p = copy.deepcopy(P[10]._p); pic3 = copy.deepcopy(pic_p._p); cap3 = copy.deepcopy(cap._p)
cap._p.addnext(sc_p); sc_p.addnext(pic3); pic3.addnext(cap3)
settext(DP(sc_p, P[5]._parent), SCORES)
p3 = DP(pic3, P[5]._parent)
for r in p3.runs: r._r.getparent().remove(r._r)
p3.add_run().add_picture(f"{FIG}/fig14_extension_dumbbell.png", width=Inches(W3))
c3 = DP(cap3, P[5]._parent); c3.runs[0].text = "Figure 3."
c3.runs[1].text = " iLISI and cLISI in the three embeddings. Circles are scVI means over 5 seeds (light: no batch key, control; dark: batch = patient, test) and diamonds are the PCA baseline. The arrow marks the change from control to test."
P[16]._p.getparent().remove(P[16]._p)                      # stray empty paragraph before the references
d.save(f"{D}/REPORT_3page_v2.docx")

# ---- page-count estimate from the saved file ----
from reportlab.lib.pagesizes import letter
from reportlab.lib.styles import ParagraphStyle
from reportlab.lib.units import inch
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.platypus import SimpleDocTemplate, Paragraph, Image
pdfmetrics.registerFont(TTFont("Arial", ARIAL)); pdfmetrics.registerFont(TTFont("Arial-Bold", ARIAL_BOLD))
d = Document(f"{D}/REPORT_3page_v2.docx"); story = []; words = 0; refwords = 0; inref = False
esc = lambda t: t.replace("&", "&amp;").replace("<", "&lt;")
for p in d.paragraphs:
    if p._p.xpath(".//pic:pic"):
        s = d.inline_shapes[len([x for x in story if isinstance(x, Image)])]
        story.append(Image(d.part.related_parts[s._inline.graphic.graphicData.pic.blipFill.blip.embed].blob and
                           f"{FIG}/" + ["fig13_control_values.png", "fig23_umap_report_patient.png", "fig14_extension_dumbbell.png"][len([x for x in story if isinstance(x, Image)])],
                           width=s.width.inches * inch, height=s.height.inches * inch)); continue
    if not p.runs: continue
    sz = p.runs[0].font.size.pt if p.runs[0].font.size else 11; bold = bool(p.runs[0].bold) and len(p.text) < 100
    after = p.paragraph_format.space_after.pt if p.paragraph_format.space_after is not None else 0
    before = p.paragraph_format.space_before.pt if p.paragraph_format.space_before is not None else 0
    if "References" in p.text: inref = True
    words += len(p.text.split()); refwords += len(p.text.split()) if inref else 0
    html = "".join(f"<b>{esc(r.text)}</b>" if r.bold else esc(r.text) for r in p.runs).replace("\n", "<br/>")
    story.append(Paragraph(html, ParagraphStyle("x", fontName="Arial-Bold" if bold else "Arial", fontSize=sz, leading=sz * 1.15,
                 spaceAfter=after, spaceBefore=before, alignment=4 if (not bold and sz == 11) else 0, keepWithNext=int(bold))))
from reportlab.lib.fonts import addMapping
addMapping("Arial", 1, 0, "Arial-Bold")
pg = []; H = sum(f.wrap(6.5 * inch, 9 * inch)[1] + f.getSpaceAfter() + f.getSpaceBefore() for f in story) / inch; print(f"content height: {H:.1f} in of 36.0 available on 4 pages")
SimpleDocTemplate(f"{D}/outputs/REPORT_3page_v2_layoutcheck.pdf", pagesize=letter, leftMargin=inch, rightMargin=inch, topMargin=inch, bottomMargin=inch).build(
    story, onFirstPage=lambda c, x: pg.append(x.page), onLaterPages=lambda c, x: pg.append(x.page))
print("pages:", max(pg), "| words:", words, "| of which references:", refwords)
