# -*- coding: utf-8 -*-
"""
19_supp_tables_minor.py - supplementary-table updates for Reviewer 2 MINOR comments:
  (1) Table S18: full member lists of the 15 curated gene sets
  (2) Table S1 new sheets:
      S1d_donor_age_groups   - per-donor age ranges (exact ages not deposited)
      S1e_nuclei_matrix      - nuclei per donor x cell type (10 x 10)
      S1f_ATAC_QC_note       - per-sample ATAC QC + TSS/FRiP availability note
"""
import pandas as pd, numpy as np, openpyxl
from openpyxl.styles import Font

ROOT = r"D:/workbuddy/outputs/2026-10-25-20-23-31"
RES  = ROOT + r"/results/GSE268953"
TAB  = RES + r"/submission/Tables"

# ---------- (1) Table S18: the 15 curated gene sets ----------
import re
src = open(ROOT + r"/scripts/13_pathway_summary.R", encoding="utf-8").read()
block = src[src.index("gene_sets <- list("):src.index(")\n\nsumm.list")]
pairs = re.findall(r'(\w+)\s*=\s*c\(([^)]*)\)', block, flags=re.S)
rows = []
for name, body in pairs:
    genes = [g.strip().strip('"') for g in body.replace("\n", " ").split(",") if g.strip()]
    for i, g in enumerate(genes, 1):
        rows.append({"gene_set": name, "member_index": i, "gene": g})
gs = pd.DataFrame(rows)
print("gene sets:", gs.gene_set.nunique(), "| members:", len(gs))
with pd.ExcelWriter(f"{TAB}/Table_S18_Curated_gene_sets.xlsx", engine="openpyxl") as w:
    gs.to_excel(w, sheet_name="S18_gene_set_members", index=False)
    # overview sheet
    ov = gs.groupby("gene_set").size().rename("n_members").reset_index()
    ov.to_excel(w, sheet_name="S18_overview", index=False)
    for ws in w.book.worksheets:
        ws["A1"].font = Font(bold=True)
print("Table_S18 written")

# ---------- (2) Table S1 new sheets ----------
path1 = f"{TAB}/Table_S1_Sample_QC_and_cell_composition.xlsx"
wb = openpyxl.load_workbook(path1)

# S1d donor age groups
meta = pd.read_csv(RES + r"/cell_metadata.csv")
donors = [f"Young_{i}" for i in range(1, 6)] + [f"Aged_{i}" for i in range(1, 6)]
grp = ["Young"] * 5 + ["Aged"] * 5
n_nuc = [int((meta["sample"] == d).sum()) for d in donors]
s1d = pd.DataFrame({"sample": donors, "group": grp, "age_range_years": ["20-27"] * 5 + ["60-77"] * 5,
                    "n_nuclei_total": n_nuc,
                    "note": ["Exact per-donor ages were not deposited with GSE268953; "
                             "group age ranges (young 20-27 y, aged 60-77 y) are as stated in the original publication."] * 10})
ws = wb.create_sheet("S1d_donor_age_groups")
ws.append(list(s1d.columns))
for r in s1d.itertuples(index=False):
    ws.append(list(r))
ws["A1"].font = Font(bold=True)

# S1e nuclei matrix
pt = meta.pivot_table(index="celltype", columns="sample", values="barcode", aggfunc="count").fillna(0).astype(int)
pt = pt[donors]
ws = wb.create_sheet("S1e_nuclei_donors_x_celltype")
ws.append(["celltype"] + donors)
for ct, row in pt.iterrows():
    ws.append([ct] + [int(v) for v in row.values])
ws["A1"].font = Font(bold=True)

# S1f ATAC QC note
qc = pd.read_csv(RES + r"/per_sample_qc.csv")
ws = wb.create_sheet("S1f_ATAC_QC_and_TSS_FRiP_note")
ws.append(["NOTE", "Per-sample snATAC QC available from the filtered count matrices: median ATAC fragments "
                   "per nucleus (column median_atac, see S1a) and nuclei retained. TSS enrichment and FRiP "
                   "require the original fragment files (fragments.tsv.gz), which are not deposited with "
                   "GSE268953 (GEO provides filtered count matrices only); these two metrics therefore cannot "
                   "be recomputed post hoc. FRiP-like information is partially reflected by the consensus-peak "
                   "support statistics (Table S3b) and per-sample median ATAC fragments (S1a)."])
ws.append([])
for c in qc.columns:
    ws.append([c])
ws["A1"].font = Font(bold=True)
wb.save(path1)
print("Table S1 sheets added:", wb.sheetnames)
