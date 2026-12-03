# ============================================================
# rev2 #18 - re-render 4 panels at 600 dpi under the SINGLE DA
#   threshold (padj < 0.05; reviewer minor comment 4):
#   p_DA_counts_600.png            (Fig 2a; was |LFC|>1 based)
#   coupling_FAP_600.png           (Fig 4a; new coupling run)
#   coupling_class_fraction_600.png(Fig 4b)
#   p_regchain_600.png             (Fig 4d; new chain run)
# Panel filenames kept identical for scripts/49_compose_final.py.
# ============================================================
.libPaths(c("C:/Users/wang/R/win-library/4.5", .libPaths()))
suppressMessages({library(data.table); library(ggplot2); library(ggrepel)})
proj   <- "D:/workbuddy/outputs/2026-10-25-20-23-31"
out.dir <- file.path(proj, "results/GSE268953")
pan.dir <- file.path(out.dir, "panels_600dpi")
DPI <- 600
COL_UP <- "#C0392B"; COL_DOWN <- "#2E86C1"
pal <- c(Coupled_up = "#C0392B", Coupled_down = "#1F618D",
         Chromatin_primed = "#E67E22", Chromatin_poised_down = "#7FB3D5",
         RNA_only_up = "#F5B7B1", RNA_only_down = "#AED6F1", Unchanged = "grey85")

## ---- Fig 2a: DA counts at padj<0.05 (single threshold) ----
da <- fread(file.path(out.dir, "DA_peaks_Aged_vs_Young_by_celltype.csv"))
da.sig <- da[!is.na(padj) & padj < 0.05]
da.sig[, dir := ifelse(log2FoldChange > 0, "Up in Aged", "Down in Aged")]
ct.order <- c("MuSC","Myonuclei","SMC/Pericyte","EC","Macrophage","T/NK cells","FAP")
da.sum <- da.sig[, .N, by = .(celltype, dir)]
pDA <- ggplot(da.sum, aes(factor(celltype, levels = ct.order), N, fill = dir)) +
  geom_col(width = 0.72) +
  geom_text(aes(label = N, group = dir), position = position_stack(vjust = 0.5),
            size = 2.9, colour = "white") +
  scale_fill_manual(values = c("Up in Aged" = COL_UP, "Down in Aged" = COL_DOWN), name = NULL) +
  labs(x = NULL, y = "Differentially accessible peaks\n(padj < 0.05)",
       title = "Chromatin accessibility changes with age") +
  theme_classic(11) + theme(axis.text.x = element_text(angle = 30, hjust = 1),
                            legend.position = "top", plot.title = element_text(face = "bold", size = 11))
ggsave(file.path(pan.dir, "p_DA_counts_600.png"), pDA, width = 6.2, height = 3.4, dpi = DPI)
cat("p_DA_counts_600.png\n"); print(da.sum[order(celltype)])

## ---- Fig 4a/4b: coupling scatter + class fractions ----
cpl <- fread(file.path(out.dir, "coupling_gene_level_by_celltype.csv"))
summC <- fread(file.path(out.dir, "coupling_summary_by_celltype.csv"))
m <- cpl[celltype == "FAP"]
m[, label := ifelse(class %in% c("Coupled_up", "Coupled_down", "Chromatin_primed") &
                      max_abs_lfc >= 1.5, gene, "")]
pCP <- ggplot(m, aes(chrom_score, rna_lfc)) +
  geom_point(aes(colour = class), size = 1.6, alpha = 0.75) +
  geom_hline(yintercept = 0, linetype = 2, colour = "grey40") +
  geom_vline(xintercept = 0, linetype = 2, colour = "grey40") +
  scale_colour_manual(values = pal, name = NULL) +
  labs(x = "chromatin accessibility change (mean log2FC of linked DA peaks)",
       y = "RNA expression change (donor pseudobulk log2FC)",
       title = "FAP: chromatin vs transcriptome in ageing",
       subtitle = sprintf("Spearman rho = %.3f | Fisher OR = %.2f (p = %.3g)",
                          summC[celltype == "FAP", spearman_rho],
                          summC[celltype == "FAP", fisher_OR],
                          summC[celltype == "FAP", fisher_p])) +
  theme_bw(base_size = 11) +
  theme(legend.position = "bottom", legend.text = element_text(size = 8))
if (any(m$label != "")) pCP <- pCP + geom_text_repel(aes(label = label), size = 2.6, max.overlaps = 25)
ggsave(file.path(pan.dir, "coupling_FAP_600.png"), pCP, width = 7.2, height = 6, dpi = DPI)
cat("coupling_FAP_600.png | FAP linked genes:", nrow(m), "\n")

bar <- cpl[, .N, by = .(celltype, class)]
bar[, frac := N / sum(N), by = celltype]
p2 <- ggplot(bar[class != "Unchanged"], aes(celltype, frac, fill = class)) +
  geom_col(width = 0.72) +
  scale_fill_manual(values = pal, name = NULL) +
  scale_y_continuous(labels = function(x) scales::percent(x)) +
  labs(x = NULL, y = "fraction of genes with a linked DA peak",
       title = "Chromatin-transcriptome coupling classes") +
  theme_classic(11) + theme(axis.text.x = element_text(angle = 30, hjust = 1), legend.position = "top")
ggsave(file.path(pan.dir, "coupling_class_fraction_600.png"), p2, width = 6.4, height = 4.2, dpi = DPI)
cat("coupling_class_fraction_600.png\n")

## ---- Fig 4d: regulatory chain (from updated regulatory_chain_FAP.csv) ----
rc <- fread(file.path(out.dir, "regulatory_chain_FAP.csv"))
rc.sig <- rc[p_binom < 0.05 & DA_direction == "up"][order(median_rna_lfc)]
rc.sig[, TF := factor(TF, levels = TF)]
pCH <- ggplot(rc.sig, aes(TF, frac_rna_up)) +
  geom_col(aes(fill = frac_rna_up), width = 0.72) +
  geom_hline(yintercept = 0.5, linetype = 2, colour = "grey40") +
  scale_fill_gradient2(low = "#2E86C1", mid = "#F4D03F", high = "#C0392B",
                       midpoint = 0.65, name = NULL) +
  coord_flip() +
  labs(x = NULL, y = "Fraction of linked target genes up-regulated in Aged FAP",
       title = "TF -> open enhancer -> target-gene chain (FAP)") +
  theme_classic(11) + theme(legend.position = "none",
                            plot.title = element_text(face = "bold", size = 11))
ggsave(file.path(pan.dir, "p_regchain_600.png"), pCH, width = 4.6, height = 3.4, dpi = DPI)
cat("p_regchain_600.png | TFs:", nrow(rc.sig), "\n")
