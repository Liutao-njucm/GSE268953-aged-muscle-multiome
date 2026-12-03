# rev2 #26 (final consistency pass): rebuild stale supplementary tables from the
# single-threshold / unified-chromVAR results produced by scripts_rev2 16/17/04b.
#   - Table_S3a: padj < 0.05 only (1,588 peaks; was the old |LFC|>1 subset, 836)
#   - Table_S7 : coupling gene-level + summary (1,297 FAP genes, OR 2.17) with
#                class rename Chromatin_poised_down -> Chromatin_closed; S7c unchanged source
#   - Table_S8 : regulatory chain (single threshold, 51 rows)
#   - Table_S2 : S2b replaced by unified-chromVAR aging score (min padj 0.55)
#   - Table_S4 : S4b/S4c relabeled as original implementation; add S4e (unified
#                FAP donor tests, all motifs) and S4f (unified clock motifs, FAP)
import openpyxl, os
import pandas as pd
from openpyxl.utils.dataframe import dataframe_to_rows

ROOT = r"D:/workbuddy/outputs/2026-10-25-20-23-31/results/GSE268953"
OUT = os.path.join(ROOT, "submission", "Tables")
R = lambda *p: os.path.join(ROOT, *p)


def write_sheet(xw, name, note, df):
    banner = pd.DataFrame({"NOTE": [note]})
    banner.to_excel(xw, sheet_name=name, index=False, startrow=0)
    df.to_excel(xw, sheet_name=name, index=False, startrow=3)


def rename_poised(df):
    n = 0
    for c in df.columns:
        if c == "class":
            df[c] = df[c].replace("Chromatin_poised_down", "Chromatin_closed"); n += int((df[c] == "Chromatin_closed").sum())
        if str(c).startswith("n_Chromatin_poised"):
            df.rename(columns={c: "n_Chromatin_closed"}, inplace=True); n += 1
    print("  renamed poised->closed:", n)
    return df


# ---------------- S3a ----------------
print("[S3a]")
da = pd.read_csv(R("DA_peaks_Aged_vs_Young_by_celltype.csv"))
ann = pd.read_csv(R("peak_annotation.csv"))
sig = da[da["padj"] < 0.05].copy()
ann_slim = ann[["peak_id", "chr", "start", "end", "width", "support", "symbol",
                "dist_to_tss", "in_gene_body", "region_class", "linked_gene"]].copy()
sig = sig.merge(ann_slim[["peak_id", "symbol", "dist_to_tss", "region_class", "linked_gene"]],
                on="peak_id", how="left")
sig = sig.sort_values(["celltype", "padj"])
print("  significant (padj<0.05):", len(sig))
assert len(sig) == 1588, len(sig)
path = os.path.join(OUT, "Table_S3a_Significant_DA_peaks.xlsx")
with pd.ExcelWriter(path, engine="openpyxl") as xw:
    write_sheet(xw, "S3a_significant_DA_peaks",
                "Table S3a. Significant differentially accessible peaks (padj < 0.05, the single DA "
                "threshold used throughout; donor pseudo-bulk DESeq2, 5 vs 5) with gene annotation. "
                "Full unfiltered DESeq2 output: Table S3c.", sig)
print("  wrote", path)

# ---------------- S7 ----------------
print("[S7]")
cpl = rename_poised(pd.read_csv(R("coupling_gene_level_by_celltype.csv")))
summ = rename_poised(pd.read_csv(R("coupling_summary_by_celltype.csv")))
clk = pd.read_csv(R("clock_locus_accessibility.csv"))
fap = summ[summ["celltype"] == "FAP"].iloc[0]
assert int(fap["n_genes_linked"]) == 1297 and abs(fap["fisher_OR"] - 2.17) < 0.01, fap
path = os.path.join(OUT, "Table_S7_Chromatin_RNA_coupling.xlsx")
with pd.ExcelWriter(path, engine="openpyxl") as xw:
    write_sheet(xw, "S7a_coupling_gene_level",
                "Table S7a. Gene-level chromatin-RNA coupling (linked DA-peak score vs RNA log2FC; "
                "single DA threshold padj < 0.05; RNA-side class threshold padj < 0.05 with "
                "|log2FC| > 0.5).", cpl)
    write_sheet(xw, "S7b_coupling_summary",
                "Table S7b. Coupling-class fractions and Fisher tests per cell type (Fig. 4B; "
                "1,297 linked genes in FAP, Fisher OR = 2.17, p = 3.3e-08).", summ)
    write_sheet(xw, "S7c_clock_locus_ATAC",
                "Table S7c. Pseudo-bulk accessibility at NR1D1, PER1, DBP and HLF loci, including the "
                "promoter-proximal peak nearest each TSS (Fig. 5C).", clk)
print("  wrote", path)

# ---------------- S8 ----------------
print("[S8]")
rc = pd.read_csv(R("regulatory_chain_FAP.csv"))
assert len(rc) == 51, len(rc)
path = os.path.join(OUT, "Table_S8_Regulatory_chain_FAP.xlsx")
with pd.ExcelWriter(path, engine="openpyxl") as xw:
    write_sheet(xw, "S8_regulatory_chain",
                "Table S8. TF -> open enhancer -> target-gene chains in aged FAPs (single DA threshold "
                "padj < 0.05; exact binomial test against 0.5 and Fisher test against the cell-type "
                "background; Fig. 4D).", rc)
print("  wrote", path)

# ---------------- S2 (replace S2b with unified) ----------------
print("[S2b]")
un = pd.read_csv(R("rev2", "unified_aging_score_by_celltype.csv"))
un.columns = ["celltype", "mean_Young", "mean_Aged", "delta", "p", "padj"]
assert abs(un["padj"].min() - 0.549) < 0.01, un
src = os.path.join(OUT, "Table_S2_Cell_composition_statistics.xlsx")
wb = openpyxl.load_workbook(src)
if "S2b_chromatin_aging_score" in wb.sheetnames:
    del wb["S2b_chromatin_aging_score"]
wb.save(src)
with pd.ExcelWriter(src, engine="openpyxl", mode="a", if_sheet_exists="replace") as xw:
    pass  # placeholder to keep writer import pattern; real write below
# openpyxl append via pandas
import pandas as pd2
with pd.ExcelWriter(src, engine="openpyxl", mode="a", if_sheet_exists="replace") as xw:
    book = xw.book
    ws = book["S2a_proportion_tests"] if "S2a_proportion_tests" in book.sheetnames else None
    banner = pd.DataFrame({"NOTE": ["Table S2b. ATAC-based chromatin ageing score per cell type under the "
                                    "unified chromVAR implementation (single 45,709-peak set with >= 1 fragment "
                                    "in every sample; 25 shared GC/accessibility-matched backgrounds; BH-adjusted "
                                    "Welch tests; see Fig. 2C). No cell type is significant (min BH padj = 0.55)."]})
    banner.to_excel(xw, sheet_name="S2b_chromatin_aging_score", index=False, startrow=0)
    un.to_excel(xw, sheet_name="S2b_chromatin_aging_score", index=False, startrow=3)
print("  wrote", src)

# ---------------- S4 (relabel S4b/S4c notes; add S4e/S4f) ----------------
print("[S4]")
p4 = os.path.join(OUT, "Table_S4_Motif_enrichment_and_TF_activity.xlsx")
wb = openpyxl.load_workbook(p4)
for sn, txt in [
    ("S4b_chromVAR_by_celltype",
     "Table S4b. chromVAR motif activity, aged vs young, per cell type (5 vs 5) - ORIGINAL "
     "per-sample peak-set implementation (superseded for Fig. 2 by the unified implementation, "
     "see S4e-S4f)."),
    ("S4c_chromVAR_global",
     "Table S4c. chromVAR motif activity, global (all nuclei) - ORIGINAL per-sample peak-set "
     "implementation (superseded for Fig. 2 by the unified implementation, see S4e-S4f)."),
]:
    ws = wb[sn]
    ws.cell(row=2, column=1).value = txt
ud = pd.read_csv(R("rev2", "unified_motif_donor_tests_all.csv"))
uc = pd.read_csv(R("rev2", "unified_clock_motif_tests_FAP.csv"))
wb.save(p4)
with pd.ExcelWriter(p4, engine="openpyxl", mode="a", if_sheet_exists="replace") as xw:
    banner = pd.DataFrame({"NOTE": ["Table S4e. Donor-level motif deviation tests in FAP under the unified "
                                    "chromVAR implementation (single 45,709-peak set; aged vs young, 5 vs 5 "
                                    "Welch tests, BH-corrected across motifs). No motif reaches BH < 0.05, "
                                    "i.e. the ageing signature does not regenerate (supports Fig. 2C and "
                                    "Results 3.1)."]})
    banner.to_excel(xw, sheet_name="S4e_unified_FAP_donor_tests", index=False, startrow=0)
    ud.to_excel(xw, sheet_name="S4e_unified_FAP_donor_tests", index=False, startrow=3)
    banner = pd.DataFrame({"NOTE": ["Table S4f. Clock-motif deviations in FAP under the unified chromVAR "
                                    "implementation (per-donor deviation z-scores, aged vs young; Welch and "
                                    "donor-level Wilcoxon tests; supports Fig. 2C)."]})
    banner.to_excel(xw, sheet_name="S4f_unified_clock_motifs_FAP", index=False, startrow=0)
    uc.to_excel(xw, sheet_name="S4f_unified_clock_motifs_FAP", index=False, startrow=3)
print("  wrote", p4)

print("DONE")
