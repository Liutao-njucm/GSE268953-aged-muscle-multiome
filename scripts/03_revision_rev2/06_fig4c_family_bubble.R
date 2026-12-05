# ============================================================
# rev2 figure: Fig 4C redraw - motif FAMILY merged enrichment
#   Old: per-motif OR vs TF RNA log2FC (clock TFs only)
#   New: clock-related motif FAMILIES (redundancy-merged, corr>=0.6
#        complete linkage) with family-level OR vs family TF RNA
#        log2FC; shows CEBP-dominant shared element, RORE/ROR
#        merged, PAR-bZIP, CLOCK/E-box not enriched.
# Output: figures/fig4c_clock_family_bubble.png (300 dpi)
# ============================================================
.libPaths(c("C:/Users/wang/R/win-library/4.5", .libPaths()))
suppressMessages({library(ggplot2); library(ggrepel); library(data.table)})
proj <- "D:/workbuddy/outputs/2026-10-25-20-23-31"
out.dir <- file.path(proj, "results/GSE268953")
rev.dir <- file.path(out.dir, "rev2")

fam <- fread(file.path(rev.dir, "fap_family_enrichment.csv"))
# family label mapping (from 05_motif_family_rev2.R clustering)
fam.map <- data.table(
  ids = c("MA0639.2;MA0843.2;MA0043.4;MA0025.3",
          "MA0838.1;MA0102.5;MA0466.4;MA0836.3;MA1636.2",
          "MA1532.2;MA1531.2",
          "MA0071.1;MA0072.2;MA1150.2;MA1151.2",
          "MA0636.1;MA0464.3;MA0819.3"),
  label = c("PAR-bZIP\n(DBP/HLF/TEF/NFIL3)",
            "CEBP\n(C/EBPa-e)",
            "RORE\n(NR1D1/2)",
            "ROR\n(RORA/B/G)",
            "CLOCK:E-box\n(CLOCK/BMAL)"))

# RNA log2FC of the family's TF(s) in aged FAP (use the primary TF per family)
pb <- readRDS(file.path(out.dir, "deg/pseudobulk_FAP.rds"))
dds.res <- fread(file.path(out.dir, "deg", "DEG_FAP.csv"))
setnames(dds.res, make.names(names(dds.res)))
tf.lfc <- dds.res[, .(gene, rna_lfc = log2FoldChange, rna_padj = padj)]
primary.tf <- data.table(label = fam.map$label,
  tf = c("DBP", "CEBPB", "NR1D1", "RORA", "CLOCK"))

d <- fam[direction == "up"]
d[, ids := family]
d <- merge(d, fam.map, by = "ids")
d <- merge(d, primary.tf, by = "label")
d <- merge(d, tf.lfc, by.x = "tf", by.y = "gene", all.x = TRUE)
d[, sig := fdr < 0.05]
# static label placement: 5 fixed points -> fully deterministic (no repel)
d[, lab_h := fcase(label %like% "^CEBP", 1,
                   label %like% "^CLOCK:E-box", 0, default = 0.5)]
d[, lab_v := fcase(label %like% "^CLOCK:E-box", 0.5, default = 0)]
d[, lab_x := fcase(label %like% "^CEBP", odds_ratio - 0.09,
                   label %like% "^CLOCK:E-box", odds_ratio + 0.06,
                   default = odds_ratio)]
d[, lab_y := fcase(label %like% "^CLOCK:E-box", -0.10,
                   default = rna_lfc + 0.14)]

p <- ggplot(d, aes(odds_ratio, rna_lfc)) +
  geom_hline(yintercept = 0, linetype = 2, colour = "grey40") +
  geom_vline(xintercept = 1, linetype = 2, colour = "grey40") +
  geom_point(aes(size = hits_fg, colour = sig), alpha = 0.85) +
  scale_colour_manual(values = c(`TRUE` = "#C0392B", `FALSE` = "grey55"),
                      labels = c(`TRUE` = "FDR < 0.05", `FALSE` = "ns"),
                      name = NULL) +
  geom_text(aes(x = lab_x, y = lab_y,
                label = paste0(label, " (OR=", round(odds_ratio, 2), ")"),
                hjust = lab_h, vjust = lab_v),
            size = 3.1, lineheight = 0.95) +
  scale_size_continuous(range = c(3, 9), name = "DA peaks with\nfamily motif") +
  labs(x = "Motif-family enrichment in FAP age-open enhancers (odds ratio)",
       y = "Primary TF mRNA change in aged FAP (log2FC)",
       title = "Redundancy-merged clock motif families: CEBP element dominates",
       subtitle = "Families from complete-linkage PWM clustering (corr >= 0.6); binomial enrichment vs all tested peaks") +
  theme_bw(base_size = 11) +
  theme(legend.box.margin = margin(0, 0, 0, 5))
ggsave(file.path(out.dir, "figures/fig4c_clock_family_bubble.png"), p,
       width = 7.5, height = 5.4, dpi = 300)
cat("saved fig4c_clock_family_bubble.png\n")
print(d[, .(label, tf, odds_ratio = round(odds_ratio, 2), fdr = signif(fdr, 3),
            rna_lfc = round(rna_lfc, 2), rna_padj = signif(rna_padj, 3))])
