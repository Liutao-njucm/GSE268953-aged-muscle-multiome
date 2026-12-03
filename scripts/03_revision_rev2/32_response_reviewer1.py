# -*- coding: utf-8 -*-
"""Build Response_to_Reviewer1_Genes.docx in the same style as the R2/R3 letters."""
import os
from docx import Document
from docx.shared import Pt, Inches
from docx.enum.text import WD_ALIGN_PARAGRAPH

GENES = r"C:\Users\wang\Desktop\投稿文章\Genes投稿"
path = os.path.join(GENES, "Response_to_Reviewer1_Genes.docx")

d = Document()
# base style
st = d.styles["Normal"]
st.font.name = "Times New Roman"
st.font.size = Pt(11)
st.paragraph_format.space_after = Pt(6)

h1 = d.add_paragraph()
r = h1.add_run("Response to Reviewer 1")
r.bold = True
r.font.size = Pt(22)
h1.style = d.styles["Heading 1"]

p = d.add_paragraph(
    "We thank Reviewer 1 for the careful reading and for the positive assessment of our "
    "genetic-association analysis. All three points have been addressed; the manuscript, the "
    "supplementary tables and the code repository (release v1.1.0) have been updated accordingly."
)

def head(text):
    p = d.add_paragraph()
    r = p.add_run(text)
    r.bold = True
    r.font.size = Pt(16)
    p.style = d.styles["Heading 2"]

def para(runs):
    """runs: list of (bold, text)"""
    p = d.add_paragraph()
    for bold, text in runs:
        r = p.add_run(text)
        r.bold = bold

def quote(text):
    p = d.add_paragraph(text)
    p.paragraph_format.left_indent = Inches(0.3)
    p.paragraph_format.space_after = Pt(4)
    for r in p.runs:
        r.italic = True

# ---------------- Comment 1 ----------------
head('Comment 1 — full gene names for the gene symbols')
quote("“since the gene symbols alone do not clearly indicate the functions of the respective genes, "
      "it would be advisable to provide a list of the full names corresponding to these symbols.”")
para([(True, "Response: "), (False, "We agree. A new supplementary table, "), (True, "Table S21 (Gene nomenclature, HGNC)"),
      (False, ", now lists the HGNC-approved full gene name, previous/alias symbols, NCBI Gene ID and a clickable "
              "NCBI link for every gene symbol used in the manuscript, figures and supplementary tables "
              "(17,944 symbols; HGNC resources in 2023 [61], retrieved 2026-12-04 via mygene.info). Scaffold "
              "accessions without an HGNC-approved name (e.g. AC/AL-prefixed unannotated loci) are explicitly "
              "flagged rather than left blank. Convenience flags mark, for each symbol, whether it belongs to the "
              "tested universe, to the significant DEG set of at least one cell type, to the chromatin-RNA coupling "
              "table (Table S7a) and to the FAP regulatory chain (Table S8), so that readers can resolve the names "
              "of the genes they encounter in any figure or table. The Methods section now states: \"all gene "
              "symbols were mapped to HGNC-approved full gene names (Table S21)\".")])

# ---------------- Comment 2 ----------------
head('Comment 2 — gene pathway analysis')
quote("“It would be good to have a gene pathway.”")
para([(True, "Response: "), (False, "We have added a fully unbiased pathway over-representation analysis of the "
      "age-associated DEGs. Direction-specific DEG sets (padj < 0.05, |log2FC| > 1) in each of the seven cell types "
      "were tested against KEGG [62] and Reactome [63] with hypergeometric tests (universe = all genes tested in the "
      "same cell type; pathway size 5–800; BH-corrected over all tested pathways within each cell type × direction × "
      "database). Results are provided as "), (True, "Table S20 (KEGG/Reactome pathway over-representation; S20a all "
      "tests, S20b significant hits)"),
      (False, " and are summarized in a new sentence in Results 3.2 and in the Figure 3 legend. "
              "Importantly, this unbiased analysis independently reproduces the curated gene-set results in Figure 3b: "
              "FAP up-regulated DEGs map to NF-kappa B, TNF, IL-17 and cytokine–cytokine-receptor signalling "
              "(the SASP programme; e.g. KEGG NF-kappa B signalling, 11/83 genes, padj = 1.7×10⁻⁴); FAP and EC "
              "down-regulated DEGs map to circadian rhythm and BMAL1:CLOCK clock pathways (KEGG circadian rhythm in "
              "FAP, 5/31, padj = 1.3×10⁻³; in EC, 3/29, padj = 9.8×10⁻⁵); and myonuclear down-regulated DEGs map to "
              "calcium signalling, glycolysis and muscle contraction (KEGG calcium signalling, 10/107, "
              "padj = 2.0×10⁻⁵). No pathway among the down-regulated MuSC/SMC-pericyte/macrophage/T-NK DEGs survives "
              "correction, consistent with the smaller effect sizes in these cell types.")])

# ---------------- Comment 3 ----------------
head('Comment 3 — PRIDE citation and wording')
quote("“Since databases like PRIDE may not be self-explanatory, it is advisable to cite relevant references. "
      "Furthermore, referring to it as 'EBI-EMBL PRIDE' would likely be clearer.”")
para([(True, "Response: "), (False, "Done. Both mentions of the repository (Methods 2.18 and Data Availability) now "
      "read \"EBI-EMBL PRIDE\" and cite the current PRIDE update paper [60] (Perez-Riverol et al., The PRIDE database "
      "at 20 years: 2025 update, Nucleic Acids Res 2025, 53, D543–D553). References [60]–[63] were added to the "
      "reference list.")])

# ---------------- closing ----------------
d.add_paragraph("")
p = d.add_paragraph(
    "We thank the reviewer again for the constructive and positive evaluation. We believe the new Tables S20 and S21 "
    "and the added citations make the manuscript substantially easier to read for non-specialists, without changing "
    "any conclusion of the study."
)

d.save(path)
print("saved", path)

# verify
d2 = Document(path)
print("paragraphs:", len(d2.paragraphs))
for p in d2.paragraphs[:4]:
    print("-", p.text[:70])
