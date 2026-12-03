# rev2 #28 (final consistency pass): refresh the loose supplementary-tables folder
# and rebuild Supplementary_Tables.zip / Supplementary_Materials_Genes.zip with
# Tables S1-S19 (+ S16c csv.gz) from the corrected submission/Tables sources.
import os, shutil, zipfile

SUP = r"C:\Users\wang\Desktop\投稿文章\Genes投稿\supplementary"
GENES = r"C:\Users\wang\Desktop\投稿文章\Genes投稿"
SUB = r"D:\workbuddy\outputs\2026-10-25-20-23-31\results\GSE268953\submission\Tables"

MAP = {
    "Table_S1_Sample_QC_and_cell_composition.xlsx": "Table S1.xlsx",    "Table_S2_Cell_composition_statistics.xlsx": "Table S2.xlsx",
    "Table_S3a_Significant_DA_peaks.xlsx": "Table S3a.xlsx",
    "Table_S4_Motif_enrichment_and_TF_activity.xlsx": "Table S4.xlsx",
    "Table_S5_DEG_per_celltype.xlsx": "Table S5.xlsx",
    "Table_S6_Pathway_and_clock_genes.xlsx": "Table S6.xlsx",
    "Table_S7_Chromatin_RNA_coupling.xlsx": "Table S7.xlsx",
    "Table_S8_Regulatory_chain_FAP.xlsx": "Table S8.xlsx",
    "Table_S9_GTEx_validation.xlsx": "Table S9.xlsx",
    "Table_S10_Cross_species_TMS_PXD043715.xlsx": "Table S10.xlsx",
    "Table_S11_Human_muscle_proteome.xlsx": "Table S11.xlsx",
    "Table_S12_TF_regulon_activity.xlsx": "Table S12.xlsx",
    "Table_S13_Plasma_translatability.xlsx": "Table S13.xlsx",
    "Table_S14_Lai_replication.xlsx": "Table S14.xlsx",
    "Table_S15_Power_aware_null.xlsx": "Table S15.xlsx",
    "Table_S16_Peak_support_and_pooled_nuclei_sensitivity.xlsx": "Table S16.xlsx",
    "Table_S17_Phase_sensitivity.xlsx": "Table S17.xlsx",
    "Table_S18_Curated_gene_sets.xlsx": "Table S18.xlsx",
    "Table_S19_LinkPeaks_correlation_links.xlsx": "Table S19.xlsx",
}
CSV_KEEP = [
    "Table S3b_Consensus_peak_annotation.csv.gz",
    "Table S3c part 1_All_DA_DESeq2_results.csv.gz",
    "Table S3c part 2_All_DA_DESeq2_results.csv.gz",
    "Table S16c_pooled_log2FC_union_peaks.csv.gz",
]

# 1) refresh loose folder (keep Table 1.docx and legacy csv.gz; replace xlsx set)
for src, dst in MAP.items():
    s = os.path.join(SUB, src)
    d = os.path.join(SUP, dst)
    shutil.copyfile(s, d)
    print("copied", dst)
# S16c per-peak csv
shutil.copyfile(os.path.join(SUB, "Table_S16c_pooled_log2FC_union_peaks.csv.gz"),
                os.path.join(SUP, "Table S16c_pooled_log2FC_union_peaks.csv.gz"))
print("copied Table S16c_pooled_log2FC_union_peaks.csv.gz")
# remove the stale, differently-named S15/S16/S17 files from earlier today
for stale in ["Table_S15_Power_null_simulation.xlsx", "Table_S16_Peak_filter_sensitivity.xlsx",
              "Table_S17_Phase_sensitivity.xlsx"]:
    p = os.path.join(SUP, stale)
    if os.path.exists(p):
        os.remove(p)
        print("removed stale", stale)

# 2) rebuild Supplementary_Tables.zip (flat, Table S1-S19 + 4 csv.gz)
z1 = os.path.join(GENES, "Supplementary_Tables.zip")
if os.path.exists(z1):
    os.remove(z1)
names = [dst for dst in MAP.values()] + CSV_KEEP
with zipfile.ZipFile(z1, "w", zipfile.ZIP_DEFLATED) as zf:
    for n in names:
        zf.write(os.path.join(SUP, n), n)
print("wrote", z1, os.path.getsize(z1) // 1024, "KB,", len(names), "files")

# 3) rebuild Supplementary_Materials_Genes.zip (PDF + Tables/)
z2 = os.path.join(GENES, "Supplementary_Materials_Genes.zip")
if os.path.exists(z2):
    os.remove(z2)
readme = """Supplementary Materials
=======================
Enhancer opening without transcriptional output in the aged human muscle niche
Haixiang Wang, Tao Liu (Nanjing University of Chinese Medicine)

Contents:
- Supplementary_Materials.pdf : Figures S1-S8 with full legends and an index of Tables S1-S19.
- Tables/Table S1-S19.xlsx    : source-data spreadsheets cited in the main text.
  Exceptions: Table S3b and Table S3c (parts 1-2) are gzip-compressed CSV files
  (too large for the xlsx format); Table S16c is a gzip-compressed CSV provided
  alongside Table S16.

Table list:
  S1  Sample-level QC and cell-type composition (S1a-S1f, incl. donor age-group note S1d)
  S2  Cell-composition statistics and unified-chromVAR chromatin ageing score (S2a-S2b)
  S3  Differential accessibility: significant DA peaks (S3a), consensus-peak annotation
      (S3b, csv.gz), complete DESeq2 output (S3c parts 1-2, csv.gz)
  S4  Motif enrichment and chromVAR activity (S4a-S4f, incl. unified implementation S4e-S4f)
  S5  Differential expression per cell type (S5a-S5b)
  S6  Directional pathway summary and circadian genes (S6a-S6d)
  S7  Chromatin-transcriptome coupling and clock-locus accessibility (S7a-S7c)
  S8  TF-enhancer-target regulatory chains in aged FAPs
  S9  GTEx v10 validation (S9a-S9d)
  S10 Cross-species checks (S10a-S10b)
  S11 Human muscle proteome re-analysis (S11a-S11d)
  S12 CollecTRI regulon and target-set analysis (S12a-S12d)
  S13 Blood translatability of the FAP SASP/ECM programme (S13a-S13c)
  S14 Independent replication in the Lai et al. atlas (S14a-S14g)
  S15 Power-aware null model for the chromatin-primed fraction (S15a-S15c)
  S16 Peak-support sensitivity and pooled-nuclei comparison (S16a-S16b; S16c csv.gz)
  S17 Circadian-phase sensitivity (S17a-S17d)
  S18 The 15 curated gene sets (overview and member lists)
  S19 Correlation-based (LinkPeaks-style) peak-gene links (S19a-S19c)
"""
with zipfile.ZipFile(z2, "w", zipfile.ZIP_DEFLATED) as zf:
    zf.writestr("README.txt", readme)
    zf.write(os.path.join(GENES, "Supplementary_Materials.pdf"), "Supplementary_Materials.pdf")
    for n in names:
        zf.write(os.path.join(SUP, n), "Tables/" + n)
print("wrote", z2, os.path.getsize(z2) // 1024, "KB")
print("DONE")
