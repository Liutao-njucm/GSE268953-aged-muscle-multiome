# rev2 #23a (Reviewer 3): rename class Chromatin_poised_down -> Chromatin_closed
# in Table S7a/S7b (xlsx). csv files renamed by 23_fig4b_rev3.R.
import openpyxl

P = r"D:\workbuddy\outputs\2026-10-25-20-23-31\results\GSE268953\submission\Tables\Table_S7_Chromatin_RNA_coupling.xlsx"
wb = openpyxl.load_workbook(P)
for sn in ("S7a_coupling_gene_level", "S7b_coupling_summary"):
    if sn not in wb.sheetnames:
        continue
    ws = wb[sn]
    hdr = {c.value: c.column for c in ws[1] if c.value}
    # find class-like columns
    for name, col in hdr.items():
        if "class" in str(name).lower() or (sn.endswith("summary") and "poised" in str(name)):
            n = 0
            for r in range(2, ws.max_row + 1):
                v = ws.cell(row=r, column=col).value
                if v == "Chromatin_poised_down":
                    ws.cell(row=r, column=col).value = "Chromatin_closed"; n += 1
                elif isinstance(v, str) and "poised_down" in v and name.startswith("n_"):
                    ws.cell(row=r, column=col).value = v.replace("Chromatin_poised_down", "Chromatin_closed"); n += 1
                elif isinstance(v, str) and v == "n_Chromatin_poised_down":
                    ws.cell(row=r, column=col).value = "n_Chromatin_closed"; n += 1
            print(sn, name, "cells changed:", n)
# header rename for summary count column
ws = wb["S7b_coupling_summary"]
for c in ws[1]:
    if c.value == "n_Chromatin_poised_down":
        c.value = "n_Chromatin_closed"
        print("S7b header renamed")
wb.save(P)
print("saved", P)
