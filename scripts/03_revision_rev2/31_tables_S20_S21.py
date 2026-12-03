# -*- coding: utf-8 -*-
"""
Build Table_S20 (pathway ORA) and Table_S21 (gene nomenclature) xlsx files
in the submission Tables folder, in the same style as script 38.
"""
import os
import pandas as pd
import openpyxl
from openpyxl.styles import Font, Alignment
from openpyxl.utils import get_column_letter

BASE = r"D:\workbuddy\outputs\2026-10-25-20-23-31\results\GSE268953"
ANNO = os.path.join(BASE, "rev2", "anno")
TAB = os.path.join(BASE, "submission", "Tables")

HEADER = "NOTE: Column descriptions are given in row 2; data start in row 4."


def write_book(path, sheets):
    """sheets: list of (sheet_name, note, dataframe)"""
    wb = openpyxl.Workbook()
    wb.remove(wb.active)
    for name, note, df in sheets:
        ws = wb.create_sheet(name[:31])
        ws.cell(row=1, column=1, value=HEADER).font = Font(italic=True, size=9)
        ws.cell(row=2, column=1, value=note).font = Font(italic=True, size=9)
        ws.append([])  # row 3 blank
        ws.append(list(df.columns))
        for c in ws[4]:
            c.font = Font(bold=True)
            c.alignment = Alignment(horizontal="center", wrap_text=True)
        for _, r in df.iterrows():
            ws.append(list(r.values))
        widths = {}
        for j, col in enumerate(df.columns, 1):
            try:
                mx = max([len(str(col))] + [len(str(v)) for v in df[col].head(200)])
            except Exception:
                mx = 14
            widths[j] = min(max(mx + 2, 9), 60)
        for j, w in widths.items():
            ws.column_dimensions[get_column_letter(j)].width = w
        ws.freeze_panes = "A5"
    wb.save(path)
    print("saved", os.path.basename(path))


# ---------------- Table S20 ----------------
ora = pd.read_csv(os.path.join(ANNO, "pathway_ORA_results.csv"))
ora["fold"] = ora["fold"].round(2)
sig20 = ora[ora["padj"] < 0.05].copy()
for c in ["p", "padj"]:
    ora[c] = ora[c].map(lambda x: f"{x:.3e}")
    sig20[c] = sig20[c].map(lambda x: f"{x:.3e}")
s20a = ora.rename(columns={
    "pathway_id": "pathway_id", "pathway_name": "pathway_name",
    "genes_in_set": "genes_in_universe", "overlap": "overlap_genes",
    "fold": "fold_enrichment", "n_sig": "n_sig_DEGs"})
s20a["genes"] = s20a["genes"].str.slice(0, 250)

write_book(os.path.join(TAB, "Table_S20_Pathway_ORA_KEGG_Reactome.xlsx"), [
    ("S20a_ORA_all_tests",
     "Unbiased pathway over-representation (hypergeometric) of the direction-specific DEGs "
     "(padj < 0.05 and |log2FC| > 1) per cell type against KEGG (release 2026-10, hsa) and Reactome "
     "(release 2026-09, human, R-HSA IDs). Universe = all genes tested in the same cell type; "
     "pathway size restricted to 5-800 universe genes; BH-corrected over all tested pathways within "
     "each (cell type x direction x database). Fold = observed/expected overlap. Supports Reviewer 1 comment 2.",
     s20a),
    ("S20b_ORA_significant",
     "Subset of S20a with BH padj < 0.05 (73 pathway hits). FAP up-regulated DEGs map to NF-kappa B, TNF, "
     "IL-17 and cytokine-cytokine-receptor signalling (SASP programme); FAP and EC down-regulated DEGs map to "
     "circadian rhythm and BMAL1:CLOCK clock pathways; Myonuclei down-regulated DEGs map to calcium signalling, "
     "glycolysis and muscle contraction; consistent with the curated gene-set analysis in Figure 3b.",
     sig20.rename(columns={
         "pathway_name": "pathway_name", "genes_in_set": "genes_in_universe",
         "overlap": "overlap_genes", "fold": "fold_enrichment", "n_sig": "n_sig_DEGs"})),
])

# ---------------- Table S21 ----------------
mp = pd.read_csv(os.path.join(ANNO, "gene_name_map.csv"))
deg = pd.read_csv(os.path.join(BASE, "deg", "DEG_all_celltypes.csv"))
deg["sig"] = (deg["padj"] < 0.05) & (deg["log2FoldChange"].abs() > 1)
sig_genes = set(deg.loc[deg["sig"], "gene"])
tested = set(deg["gene"].dropna())
coup = pd.read_csv(os.path.join(BASE, "coupling_gene_level_by_celltype.csv"))
coup_genes = set(coup["gene"].dropna()) if "gene" in coup.columns else set()
reg = pd.read_csv(os.path.join(BASE, "regulatory_chain_FAP.csv"))
reg_genes = set()
for col in reg.columns:
    if reg[col].dtype == object:
        reg_genes |= set(reg[col].dropna()) & tested

mp["entrez"] = mp["entrez"].fillna("").astype(str).str.replace(r"\.0$", "", regex=True)
mp["full_gene_name"] = mp["name"].fillna(
    "no HGNC name (non-coding RNA locus or unannotated scaffold accession)")
mp["in_DEG_tested"] = mp["query"].map(lambda g: g in tested)
mp["in_sig_DEG"] = mp["query"].map(lambda g: g in sig_genes)
mp["in_coupling"] = mp["query"].map(lambda g: g in coup_genes)
mp["in_regulatory_chain"] = mp["query"].map(lambda g: g in reg_genes)
mp["NCBI_Gene"] = mp["entrez"].map(lambda e: f"https://www.ncbi.nlm.nih.gov/gene/{e}" if e else "")
s21 = mp[["query", "full_gene_name", "alias", "entrez", "NCBI_Gene",
          "in_DEG_tested", "in_sig_DEG", "in_coupling", "in_regulatory_chain"]].rename(
    columns={"query": "gene_symbol", "alias": "previous_or_alias_symbols",
             "entrez": "NCBI_gene_ID"})

write_book(os.path.join(TAB, "Table_S21_Gene_nomenclature.xlsx"), [
    ("S21_gene_nomenclature",
     "HGNC full names for every gene symbol used in the manuscript, figures and supplementary tables "
     "(HGNC/mygene.info, retrieved 2026-12-04). Symbols are the GENCODE v44 / Seurat gene names from the "
     "published GSE268953 feature matrices; scaffold accessions without an HGNC-approved name (AC/AL-prefixed "
     "non-coding loci) are flagged. in_sig_DEG = significant DEG (padj < 0.05, |log2FC| > 1) in at least one "
     "cell type; in_coupling = present in the chromatin-RNA coupling gene table (Table S7a); "
     "in_regulatory_chain = present in the FAP regulatory-chain table (Table S8). Supports Reviewer 1 comment 1.",
     s21),
])

print("S21 rows:", len(s21), "| mapped names:", mp["name"].notna().sum())
