# rev2 #27 (final consistency pass): rebuild the Supplementary Materials PDF source
# document with S1-S8 figures + legends and a Tables S1-S21 index.
# Based on 186_supp_pdf.py; legends harvested from the CURRENT Manuscript_Genes.docx.
import re
from docx import Document
from docx.shared import Cm, Pt
from docx.enum.text import WD_ALIGN_PARAGRAPH
from PIL import Image

SRC = r"C:\Users\wang\Desktop\投稿文章\Genes投稿\Manuscript_Genes.docx"
FIGS = [r"C:\Users\wang\Desktop\投稿文章\Genes投稿\Figure S%d.png" % i for i in (1, 2, 3, 4, 5)] + [
    r"D:\workbuddy\outputs\2026-10-25-20-23-31\results\GSE268953\submission\Supplementary_Figures\FigureS%d.png" % i
    for i in (6, 7, 8, 9)]
OUT_DOCX = r"D:\workbuddy\outputs\2026-11-06-19-42-46\_supp_build_v3.docx"

# ---------------------------------------------------------------- harvest legends
src = Document(SRC)
ps = src.paragraphs
start = end = tab_end = None
for i, p in enumerate(ps):
    t = p.text.strip()
    if t == "Supplementary Figures":
        start = i
    elif t == "Supplementary Tables" and start is not None:
        end = i
    elif t == "Abbreviations" and end is not None:
        tab_end = i
assert start and end, (start, end, tab_end)
if tab_end is None:
    tab_end = len(ps)

fig_legends, tab_legends = [], []
for p in ps[start + 1:end]:
    t = p.text.strip()
    m = re.match(r"^Figure S(\d)\.", t)
    if m:
        fig_legends.append(t)
for p in ps[end + 1:tab_end]:
    t = p.text.strip()
    if re.match(r"^Table S\d+", t):
        tab_legends.append(t)
print("figures:", [f[:11] for f in fig_legends])
print("tables:", len(tab_legends))
assert len(fig_legends) == 9, len(fig_legends)
assert len(tab_legends) >= 19, len(tab_legends)

# ---------------------------------------------------------------- build document
doc = Document()
sec = doc.sections[0]
sec.page_width, sec.page_height = Cm(21.0), Cm(29.7)
for m in ("left_margin", "right_margin"):
    setattr(sec, m, Cm(2.2))
sec.top_margin, sec.bottom_margin = Cm(2.2), Cm(2.0)
st = doc.styles["Normal"]
st.font.name = "Arial"
st.font.size = Pt(10)


def para(text, size=10, bold=False, italic=False, align="left", after=6, before=0, line=1.15):
    p = doc.add_paragraph()
    pf = p.paragraph_format
    pf.space_before, pf.space_after, pf.line_spacing = Pt(before), Pt(after), line
    p.alignment = {"left": WD_ALIGN_PARAGRAPH.LEFT, "center": WD_ALIGN_PARAGRAPH.CENTER,
                   "justify": WD_ALIGN_PARAGRAPH.JUSTIFY}[align]
    r = p.add_run(text)
    r.bold, r.italic = bold, italic
    r.font.size = Pt(size)
    return p


para("Supplementary Materials", size=16, bold=True, after=2)
para("Accessibility remodelling without concordant transcriptional change in aged human "
     "muscle fibro-adipogenic progenitors", size=11.5, italic=True, after=6)
para("Haixiang Wang, Tao Liu", size=10, after=2)
para("Nanjing University of Chinese Medicine, Nanjing, Jiangsu, China", size=9, after=14)

para("Contents", size=11, bold=True, after=4, before=6)
for leg in fig_legends:
    label = leg.split(".")[0]
    short = leg.split(".")[1].strip().split(" (")[0]
    para("%s. %s" % (label, short), size=9.5, after=1)
para("Tables S1-S21: source data tables for Figures 1-6 and S1-S9 (supplied as separate "
     "spreadsheet files; the three largest tables, S3b and S3c parts 1-2, are compressed CSV).",
     size=9.5, after=1)

for leg, img in zip(fig_legends, FIGS):
    num = int(re.match(r"Figure S(\d)\.", leg).group(1))
    iw, ih = Image.open(img).size
    w_cm = 16.6
    if w_cm * ih / iw > 17.5:
        w_cm = 17.5 * iw / ih
    p = doc.add_paragraph()
    p.alignment = WD_ALIGN_PARAGRAPH.CENTER
    p.paragraph_format.space_after = Pt(6)
    p.paragraph_format.page_break_before = True
    p.add_run().add_picture(img, width=Cm(w_cm))
    cap = doc.add_paragraph()
    cap.paragraph_format.space_before = Pt(2)
    cap.paragraph_format.space_after = Pt(6)
    cap.paragraph_format.line_spacing = 1.12
    cap.alignment = WD_ALIGN_PARAGRAPH.JUSTIFY
    head, rest = leg.split(".", 1)
    r1 = cap.add_run(head + ".")
    r1.bold = True
    r1.font.size = Pt(8.8)
    r2 = cap.add_run(rest)
    r2.font.size = Pt(8.8)

h = para("Supplementary Tables", size=12, bold=True, after=4)
h.paragraph_format.page_break_before = True
para("Tables S1-S21 are supplied as separate spreadsheet files (Table S1-S21.xlsx), with the "
     "exceptions of Table S3b and Table S3c (two compressed CSV files), which are too large for "
     "the xlsx format. Each table is cited in the main text; labels in the first column identify "
     "the sub-table.", size=9.5, after=10, align="justify")
for leg in tab_legends:
    label, rest = leg.split(".", 1)
    p = doc.add_paragraph()
    p.paragraph_format.space_after = Pt(4)
    p.paragraph_format.line_spacing = 1.05
    p.alignment = WD_ALIGN_PARAGRAPH.JUSTIFY
    r1 = p.add_run(label + ".")
    r1.bold = True
    r1.font.size = Pt(8.2)
    r2 = p.add_run(rest)
    r2.font.size = Pt(8.2)

doc.save(OUT_DOCX)
print("docx built ->", OUT_DOCX)
