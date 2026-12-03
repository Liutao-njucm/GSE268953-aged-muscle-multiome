# ============================================================
# rev2 #21: Build supplementary Tables S15, S16, S17 (xlsx)
#   S15  power-aware null model (596-target version, Fig S6)
#   S16  peak-support tier sensitivity (S16a) + pooled-nuclei
#        group-level sensitivity (S16b) + per-peak pooled L2FC
#        (separate gzip CSV for the supplementary zip)
#   S17  circadian-phase sensitivity (both cohorts)
# Input: results/GSE268953/rev2/*.csv  (scripts 01, 02, 03, 20)
# Output: results/GSE268953/submission/Tables/Table_S1{5,6,7}_*.xlsx
#         + pooled_log2FC_union_peaks.csv.gz copy for packaging
# ============================================================
import pandas as pd, numpy as np, openpyxl, shutil, os

REV = r"D:\workbuddy\outputs\2026-10-25-20-23-31\results\GSE268953\rev2"
TAB = r"D:\workbuddy\outputs\2026-10-25-20-23-31\results\GSE268953\submission\Tables"

def write_xlsx(path, sheets: dict):
    with pd.ExcelWriter(path, engine="openpyxl") as w:
        for name, df in sheets.items():
            df.to_excel(w, sheet_name=name, index=False)
    print("wrote", os.path.basename(path), {k: v.shape for k, v in sheets.items()})

# ---------------- Table S15: power-aware null ----------------
it = pd.read_csv(os.path.join(REV, "power_sim_iterations.csv"))
it["null_primed_fraction"] = 1 - it["detected_fraction_of_all"]
tg = pd.read_csv(os.path.join(REV, "power_target_genes_596.csv"))
obs = 1 - 57 / 596
emp_p = float((it["null_primed_fraction"] >= obs).mean())
summ15 = pd.DataFrame({
    "quantity": ["target genes (age-open-enhancer-linked, FAP)",
                 "observed chromatin-primed fraction (1 - 57/596)",
                 "null primed-looking fraction, median",
                 "null 95% CI (2.5-97.5%)",
                 "empirical P (null >= observed)",
                 "simulations"],
    "value": [596, round(obs, 4),
              round(float(it["null_primed_fraction"].median()), 4),
              f"{it['null_primed_fraction'].quantile(0.025):.4f} - {it['null_primed_fraction'].quantile(0.975):.4f}",
              emp_p, 500]})
write_xlsx(os.path.join(TAB, "Table_S15_Power_aware_null.xlsx"), {
    "S15a_summary": summ15,
    "S15b_target_genes": tg,
    "S15c_sim_iterations": it,
})
print("S15 empirical P:", emp_p)

# ---------------- Table S16: peak-support + pooled-nuclei ----------------
tier_da = pd.read_csv(os.path.join(REV, "peakfilter_DA_counts_by_tier.csv"))
tier_coup = pd.read_csv(os.path.join(REV, "peakfilter_coupling_by_tier.csv"))
coup_summ = (tier_coup.groupby("tier")
             .agg(linked_genes=("gene", "nunique"),
                  coupled_up=("class", lambda s: int((s == "Coupled_up").sum())),
                  primed=("class", lambda s: int((s == "Chromatin_primed").sum())))
             .reset_index())
coup_summ["coupled_up_pct"] = (coup_summ.coupled_up / coup_summ.linked_genes).round(3)
coup_summ["primed_pct"] = (coup_summ.primed / coup_summ.linked_genes).round(3)
fam = pd.read_csv(os.path.join(REV, "peakfilter_family_enrichment_by_tier.csv"))

pooled_summ = pd.read_csv(os.path.join(REV, "pooled_nuclei_summary.csv"))
pooled_tier = pd.read_csv(os.path.join(REV, "pooled_by_support_tier.csv"))

write_xlsx(os.path.join(TAB, "Table_S16_Peak_support_and_pooled_nuclei_sensitivity.xlsx"), {
    "S16a_tier_DA_counts": tier_da,
    "S16a_tier_coupling": coup_summ,
    "S16a_tier_motif_families": fam,
    "S16b_pooled_summary": pooled_summ,
    "S16b_pooled_by_support": pooled_tier,
})
# per-peak table -> gzip csv next to the xlsx (packaged like Table S3b)
src = os.path.join(REV, "pooled_log2FC_union_peaks.csv.gz")
dst = os.path.join(TAB, "Table_S16c_pooled_log2FC_union_peaks.csv.gz")
shutil.copyfile(src, dst)
print("copied per-peak pooled table ->", os.path.basename(dst))

# ---------------- Table S17: phase sensitivity ----------------
dg = pd.read_csv(os.path.join(REV, "phase_donor_level_GSE268953.csv"))
dl = pd.read_csv(os.path.join(REV, "phase_donor_level_Lai.csv"))
donors = pd.concat([dg, dl], ignore_index=True)
tests = pd.concat([
    pd.read_csv(os.path.join(REV, "phase_tests_GSE268953.csv")).assign(cohort="GSE268953_FAP"),
    pd.read_csv(os.path.join(REV, "phase_tests_Lai.csv")).assign(cohort="Lai_FAP"),
], ignore_index=True)
tests = tests.rename(columns={tests.columns[0]: "test"})
ratio = pd.read_csv(os.path.join(REV, "phase_ratio_adjustment.csv"))
cos = pd.read_csv(os.path.join(REV, "phase_cosine_fit.csv"))
write_xlsx(os.path.join(TAB, "Table_S17_Phase_sensitivity.xlsx"), {
    "S17a_donor_level": donors,
    "S17b_group_tests": tests,
    "S17c_ratio_adjustment": ratio,
    "S17d_cosine_fit": cos,
})
print("done")
