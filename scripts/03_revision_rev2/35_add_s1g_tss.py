# ============================================================
# rev2 #35 (Reviewer 2 Major-3 addendum): add Table S1g
# (per-sample TSS-proximal peak-count fraction, descriptive)
# and update the S1f QC note to point to it.
# ============================================================
import pandas as pd
import openpyxl
from openpyxl.styles import Font

XLSX = r"C:\Users\wang\Desktop\投稿文章\Genes投稿\supplementary\Table S1.xlsx"
SRC = ("D:/workbuddy/outputs/2026-10-25-20-23-31/"
       "results/GSE268953/rev2/anno/tss_proximal_peak_fraction.csv")

df = pd.read_csv(SRC)
df = df[["sample", "group", "n_peaks", "n_peaks_tss_prox", "n_barcodes",
         "total_peak_counts", "tss_prox_peak_counts",
         "tss_proximal_count_fraction"]].copy()
df = df.rename(columns={
    "n_peaks": "peaks_in_deposited_matrix",
    "n_peaks_tss_prox": "peaks_within_TSS_2kb",
    "n_barcodes": "barcodes",
    "total_peak_counts": "total_peak_counts_all_peaks",
    "tss_prox_peak_counts": "peak_counts_within_TSS_2kb",
    "tss_proximal_count_fraction": "fraction_of_counts_within_TSS_2kb"})
df = df.sort_values(["group", "sample"]).reset_index(drop=True)

wb = openpyxl.load_workbook(XLSX)
if "S1g_TSS_proximal_peak_fraction" in wb.sheetnames:
    del wb["S1g_TSS_proximal_peak_fraction"]
ws = wb.create_sheet("S1g_TSS_proximal_peak_fraction")

note = ("NOTE - Descriptive peak-level TSS-proximal coverage: for each deposited sample, "
        "the fraction of peak counts (from the filtered peak-count matrix) contributed by "
        "peaks overlapping any transcription start site +/- 2 kb (UCSC refGene hg38, "
        "40,772 unique genomic TSS positions; TSS taken as txStart on + strand and txEnd on - strand). "
        "This is a distribution-of-counts metric and is NOT the ENCODE TSS enrichment "
        "score, which measures fragment cut-site frequency around the TSS and cannot be "
        "computed without fragment files (not deposited with GSE268953). Intended as "
        "supporting descriptive evidence that open signal is enriched near promoters in "
        "every sample, with no between-group difference (young 55.1 +/- 4.5% versus aged "
        "55.1 +/- 6.2%; Welch t p = 1.0).")
ws.append(["NOTE", note])
ws["A1"].alignment = openpyxl.styles.Alignment(wrap_text=True, vertical="top")
ws.column_dimensions["A"].width = 18
ws.column_dimensions["B"].width = 120
ws.append([])
for c in df.columns:
    ws.append(None) if False else None
ws.append(list(df.columns))
for _, r in df.iterrows():
    ws.append(list(r.values))
for cell in ws[4]:
    cell.font = Font(bold=True)
wb.save(XLSX)
print("S1g written. sheets:", wb.sheetnames)

# ---- update S1f note ----
wsf = wb["S1f_ATAC_QC_and_TSS_FRiP_note"]
old_key = "these two metrics therefore cannot be recomputed post hoc."
for row in wsf.iter_rows():
    for cell in row:
        if isinstance(cell.value, str) and old_key in cell.value:
            cell.value = cell.value.replace(
                old_key,
                "these two metrics therefore cannot be recomputed post hoc. "
                "As a descriptive peak-level substitute, the fraction of per-sample "
                "peak counts within TSS +/- 2 kb is provided in sheet S1g.")
            print("S1f note updated")
wb.save(XLSX)
