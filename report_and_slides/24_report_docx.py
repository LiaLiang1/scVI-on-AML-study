"""Build REPORT_3page.docx from REPORT_3page.md (Arial 11 pt, 1-inch margins, US Letter), plus a reportlab PDF with the
same font, sizes, spacing and figure width, used only to estimate the page count (no Word renderer on the cluster)."""
import re, sys
sys.path.insert(0, "/project2/sli68423_1316/users/yueshan/fproject/pylib")
sys.path.insert(0, "/project2/sli68423_1316/users/yueshan/bm_pilot/pylib")
from docx import Document
from docx.shared import Pt, Inches
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.oxml.ns import qn
import os, sys; sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))  # scripts/ holds common.py
from common import D, ARIAL, ARIAL_BOLD

BODY, H1, H2, AFTER, FIGW = 11, 15, 12.5, 6, 6.5
blocks = [b.strip() for b in open(f"{D}/REPORT_3page.md").read().split("\n\n") if b.strip()]
TOK = re.compile(r"(\*\*.+?\*\*|\*.+?\*|`.+?`)")
def runs(text):
    for t in TOK.split(text):
        if not t: continue
        if t.startswith("**"): yield t[2:-2], "b"
        elif t.startswith("*"): yield t[1:-1], "i"
        elif t.startswith("`"): yield t[1:-1], ""
        else: yield t, ""

doc = Document(); s = doc.sections[0]
s.page_width, s.page_height = Inches(8.5), Inches(11)
s.left_margin = s.right_margin = s.top_margin = s.bottom_margin = Inches(1)
st = doc.styles["Normal"]; st.font.name = "Arial"; st.font.size = Pt(BODY)
st.element.rPr.rFonts.set(qn("w:eastAsia"), "Arial"); st.element.rPr.rFonts.set(qn("w:cs"), "Arial")
def para(text, size=BODY, bold=False, before=0, after=AFTER, keep=False, align=None):
    p = doc.add_paragraph(); f = p.paragraph_format
    f.space_before, f.space_after, f.line_spacing, f.keep_with_next = Pt(before), Pt(after), 1.0, keep
    if align: p.alignment = align
    for t, k in runs(text):
        r = p.add_run(t); r.font.name = "Arial"; r.font.size = Pt(size); r.bold = bold or k == "b"; r.italic = k == "i"
    return p
for b in blocks:
    if b.startswith("# "): para(b[2:], H1, True, after=8)
    elif b.startswith("## "): para(b[3:], H2, True, before=8, after=4, keep=True)
    elif b.startswith("!["):
        p = doc.add_paragraph(); p.alignment = WD_ALIGN_PARAGRAPH.CENTER; p.paragraph_format.space_after = Pt(3); p.paragraph_format.keep_with_next = True
        p.add_run().add_picture(f"{D}/" + re.search(r"\((.+?)\)", b).group(1), width=Inches(FIGW))
    elif b.startswith("**Figure"): para(b, BODY - 1.5)
    else: para(b, align=WD_ALIGN_PARAGRAPH.JUSTIFY)
doc.save(f"{D}/REPORT_3page.docx")

# ---- page-count estimate ----
from reportlab.lib.pagesizes import letter
from reportlab.lib.styles import ParagraphStyle
from reportlab.lib.units import inch
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.lib.fonts import addMapping
from reportlab.platypus import SimpleDocTemplate, Paragraph, Image
from PIL import Image as PI
pdfmetrics.registerFont(TTFont("Arial", ARIAL)); pdfmetrics.registerFont(TTFont("Arial-Bold", ARIAL_BOLD))
for bb, ii in [(0, 0), (0, 1)]: addMapping("Arial", bb, ii, "Arial")
for bb, ii in [(1, 0), (1, 1)]: addMapping("Arial", bb, ii, "Arial-Bold")
L = 1.15                                                   # Word single spacing for Arial = 1.15 x font size
P = lambda n, sz, **k: ParagraphStyle(n, fontName=k.pop("font", "Arial"), fontSize=sz, leading=sz * L, **k)
S = {"h1": P("h1", H1, font="Arial-Bold", spaceAfter=8), "h2": P("h2", H2, font="Arial-Bold", spaceBefore=8, spaceAfter=4, keepWithNext=1),
     "p": P("p", BODY, spaceAfter=AFTER, alignment=4), "cap": P("cap", BODY - 1.5, spaceAfter=AFTER)}
fmt = lambda t: "".join(f"<b>{x}</b>" if k == "b" else f"<i>{x}</i>" if k == "i" else x for x, k in runs(t.replace("&", "&amp;").replace("<", "&lt;")))
story = []
for b in blocks:
    if b.startswith("# "): story.append(Paragraph(fmt(b[2:]), S["h1"]))
    elif b.startswith("## "): story.append(Paragraph(fmt(b[3:]), S["h2"]))
    elif b.startswith("!["):
        path = f"{D}/" + re.search(r"\((.+?)\)", b).group(1); w, h = PI.open(path).size
        story.append(Image(path, width=FIGW * inch, height=FIGW * inch * h / w))
    elif b.startswith("**Figure"): story.append(Paragraph(fmt(b), S["cap"]))
    else: story.append(Paragraph(fmt(b), S["p"]))
pages = []
def count(c, d): pages.append(d.page)
SimpleDocTemplate(f"{D}/outputs/REPORT_3page_layoutcheck.pdf", pagesize=letter, leftMargin=inch, rightMargin=inch, topMargin=inch, bottomMargin=inch).build(story, onFirstPage=count, onLaterPages=count)
print("pages:", max(pages), "| words:", sum(len(b.split()) for b in blocks))
