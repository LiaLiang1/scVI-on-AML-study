"""Render REPORT.md (headings, paragraphs, bullets, tables, images) to REPORT.pdf in Arial.
Run with any python that can see bm_pilot/pylib (reportlab + PIL)."""
import re, sys
sys.path.insert(0, "/project2/sli68423_1316/users/yueshan/bm_pilot/pylib")
from reportlab.lib import colors
from reportlab.lib.pagesizes import letter
from reportlab.lib.styles import ParagraphStyle
from reportlab.lib.units import inch
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.lib.fonts import addMapping
from reportlab.platypus import (SimpleDocTemplate, Paragraph, Spacer, Table, TableStyle, Image,
                                ListFlowable, ListItem, KeepTogether)
from PIL import Image as PILImage
import os, sys; sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))  # scripts/ holds common.py
from common import D, ARIAL, ARIAL_BOLD

pdfmetrics.registerFont(TTFont("Arial", ARIAL)); pdfmetrics.registerFont(TTFont("Arial-Bold", ARIAL_BOLD))
for b, i in [(0, 0), (0, 1)]: addMapping("Arial", b, i, "Arial")          # no italic face: italics render upright
for b, i in [(1, 0), (1, 1)]: addMapping("Arial", b, i, "Arial-Bold")

INK, MUTED, RULE, HEAD_BG = colors.HexColor("#1f1f1c"), colors.HexColor("#55554f"), colors.HexColor("#d6d5ce"), colors.HexColor("#f1f0ea")
S = {"h1": ParagraphStyle("h1", fontName="Arial-Bold", fontSize=15, leading=19, textColor=INK, spaceAfter=8),
     "h2": ParagraphStyle("h2", fontName="Arial-Bold", fontSize=12, leading=15, textColor=INK, spaceBefore=12, spaceAfter=5, keepWithNext=1),
     "h3": ParagraphStyle("h3", fontName="Arial-Bold", fontSize=10.5, leading=13, textColor=INK, spaceBefore=8, spaceAfter=3, keepWithNext=1),
     "p": ParagraphStyle("p", fontName="Arial", fontSize=9.5, leading=13, textColor=INK, spaceAfter=5),
     "li": ParagraphStyle("li", fontName="Arial", fontSize=9.5, leading=13, textColor=INK),
     "td": ParagraphStyle("td", fontName="Arial", fontSize=8, leading=10, textColor=INK),
     "th": ParagraphStyle("th", fontName="Arial-Bold", fontSize=8, leading=10, textColor=INK)}
WIDTH = letter[0] - 1.5 * inch

def inline(t):
    t = t.replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;").replace("\\|", "|")
    t = re.sub(r"\*\*(.+?)\*\*", r"<b>\1</b>", t)
    t = re.sub(r"(?<![\w*])\*(?!\s)(.+?)(?<!\s)\*(?![\w*])", r"<i>\1</i>", t)
    t = re.sub(r"`(.+?)`", r'<font color="#55554f">\1</font>', t)
    return t.replace("→", "-&gt;")

def table(rows):
    cells = [[c.strip() for c in r.strip().strip("|").split("|")] for r in rows if not re.match(r"^\|[\s:|-]+\|$", r.strip())]
    data = [[Paragraph(inline(c), S["th" if i == 0 else "td"]) for c in row] for i, row in enumerate(cells)]
    n = len(cells[0])
    need = [max(min(max(len(r[j]) for r in cells), 34), 13) + 4 for j in range(n)]   # size columns by content, capped
    widths = [WIDTH * x / sum(need) for x in need]
    t = Table(data, colWidths=widths, repeatRows=1)
    t.setStyle(TableStyle([("BACKGROUND", (0, 0), (-1, 0), HEAD_BG), ("LINEBELOW", (0, 0), (-1, -1), 0.4, RULE),
                           ("VALIGN", (0, 0), (-1, -1), "TOP"), ("TOPPADDING", (0, 0), (-1, -1), 3),
                           ("BOTTOMPADDING", (0, 0), (-1, -1), 3)]))
    return [t, Spacer(1, 7)]

def image(path, caption):
    w, h = PILImage.open(path).size
    max_w = WIDTH if w > 1300 else 0.62 * WIDTH          # single-panel plots stay modest
    scale = min(max_w / w, 8.3 * inch / h)
    return [KeepTogether([Image(path, w * scale, h * scale),
                          Paragraph(f'<font color="#55554f">{inline(caption)}</font>', S["td"]), Spacer(1, 8)])]

lines = open(f"{D}/REPORT.md").read().splitlines()
story, i = [], 0
while i < len(lines):
    ln = lines[i]
    if not ln.strip(): i += 1; continue
    if m := re.match(r"^(#{1,3}) (.*)", ln):
        story.append(Paragraph(inline(m.group(2)), S[f"h{len(m.group(1))}"])); i += 1
    elif m := re.match(r"^!\[(.*?)\]\((.*?)\)", ln):
        story += image(f"{D}/{m.group(2)}", m.group(1)); i += 1
    elif ln.lstrip().startswith("|"):
        block = []
        while i < len(lines) and lines[i].lstrip().startswith("|"): block.append(lines[i]); i += 1
        story += table(block)
    elif re.match(r"^\s*(- |\d+\. )", ln):
        items, ordered = [], bool(re.match(r"^\s*\d+\.", ln))
        while i < len(lines) and (re.match(r"^\s*(- |\d+\. )", lines[i]) or (lines[i].startswith("  ") and lines[i].strip())):
            if lines[i].lstrip().startswith("|"):          # indented table inside a list item
                block = []
                while i < len(lines) and lines[i].lstrip().startswith("|"): block.append(lines[i].strip()); i += 1
                items.append(("table", block)); continue
            indent = len(lines[i]) - len(lines[i].lstrip())
            text = re.sub(r"^\s*(- |\d+\. )", "", lines[i])
            if re.match(r"^\s*(- |\d+\. )", lines[i]): items.append((indent, text))
            else: items[-1] = (items[-1][0], items[-1][1] + " " + text.strip())
            i += 1
        top, flow = [], None
        for it in items:
            if it[0] == "table": top.append(ListItem(Table([[x] for x in table(it[1])[:1]]), leftIndent=14)); continue
            ind, text = it
            if ind == 0: top.append([Paragraph(inline(text), S["li"])])
            else: top[-1].append(("sub", Paragraph(inline(text), S["li"])))
        flow_items = []
        for t in top:
            if isinstance(t, ListItem): flow_items.append(t); continue
            head, subs = t[0], [s[1] for s in t[1:]]
            body = [head] + ([ListFlowable([ListItem(s, leftIndent=12) for s in subs], bulletType="bullet", start="-",
                                           bulletFontName="Arial", bulletFontSize=8, leftIndent=12)] if subs else [])
            flow_items.append(ListItem(body, leftIndent=14))
        story.append(ListFlowable(flow_items, bulletType="1" if ordered else "bullet", bulletFormat="%s." if ordered else None, start=None if ordered else "•",
                                  bulletFontName="Arial", bulletFontSize=8 if not ordered else 9, leftIndent=14))
        story.append(Spacer(1, 5))
    else:
        para = []
        while i < len(lines) and lines[i].strip() and not re.match(r"^(#|!\[|\||\s*- |\s*\d+\. )", lines[i]):
            para.append(lines[i].strip()); i += 1
        text = " ".join(para)
        style = ParagraphStyle("cap", parent=S["p"], keepWithNext=1) if text.startswith("**Table") else S["p"]
        story.append(Paragraph(inline(text), style))           # table captions stay with their table

def footer(c, doc):
    c.setFont("Arial", 7.5); c.setFillColor(MUTED)
    c.drawRightString(letter[0] - 0.75 * inch, 0.5 * inch, f"Page {doc.page}")
doc = SimpleDocTemplate(f"{D}/REPORT.pdf", pagesize=letter, leftMargin=0.75 * inch, rightMargin=0.75 * inch,
                        topMargin=0.7 * inch, bottomMargin=0.75 * inch, title="scVI patient correction in AML",
                        author="yueshanl")
doc.build(story, onFirstPage=footer, onLaterPages=footer)
print("wrote", f"{D}/REPORT.pdf")
