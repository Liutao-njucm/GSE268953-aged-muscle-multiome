# ============================================================
# rev2 #23 (Reviewer 3): Figure 4a/4b rework + class relabel
#   Data/Table rename done in 23a (python). This script renders:
#   - Fig 4a scatter (coupling_FAP_600.png)
#   - Fig 4b left: class fractions (coupling_class_fraction_600.png)
#   - Fig 4b right NEW: among age-open-enhancer-linked genes,
#     stacked breakdown concordant-up / unchanged / discordant-down
#     (coupling_open_breakdown_600.png) - R3 Minor 1b
# ============================================================
.libPaths(c("C:/Users/wang/R/win-library/4.5", .libPaths()))
suppressMessages({library(data.table); library(ggplot2); library(ggrepel)})
proj <- "D:/workbuddy/outputs/2026-10-25-20-23-31"
out.dir <- file.path(proj, "results/GSE268953")
pan.dir <- file.path(out.dir, "panels_600dpi")
DPI <- 600

pal <- c(Coupled_up = "#C0392B", Coupled_down = "#1F618D",
         Chromatin_primed = "#E67E22", Chromatin_closed = "#7FB3D5",
         RNA_only_up = "#F5B7B1", RNA_only_down = "#AED6F1", Unchanged = "grey85")
cls.order <- c("RNA_only_up", "RNA_only_down", "Chromatin_primed",
               "Chromatin_closed", "Coupled_down", "Coupled_up")

cpl <- fread(file.path(out.dir, "coupling_gene_level_by_celltype.csv"))
summC <- fread(file.path(out.dir, "coupling_summary_by_celltype.csv"))

## ---- Fig 4a: scatter ----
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
cat("4a done\n")

## ---- Fig 4b left: class fractions ----
bar <- cpl[, .N, by = .(celltype, class)]
bar[, frac := N / sum(N), by = celltype]
bar[, class := factor(class, levels = cls.order)]
p2 <- ggplot(bar[!is.na(class)], aes(celltype, frac, fill = class)) +
  geom_col(width = 0.72) +
  scale_fill_manual(values = pal, name = NULL, breaks = names(pal)) +
  scale_y_continuous(labels = function(x) scales::percent(x)) +
  labs(x = NULL, y = "fraction of genes with a linked DA peak",
       title = "Chromatin-transcriptome coupling classes") +
  theme_classic(11) + theme(axis.text.x = element_text(angle = 30, hjust = 1),
                            legend.position = "top") +
  guides(fill = guide_legend(nrow = 2, byrow = TRUE))
ggsave(file.path(pan.dir, "coupling_class_fraction_600.png"), p2,
       width = 6.4, height = 4.2, dpi = DPI)
cat("4b-left done\n")

## ---- Fig 4b right NEW: age-open gene breakdown ----
# among genes with chrom_score > 0 (linked to age-open DA peaks):
#   concordant-up = Coupled_up; transcript-unchanged = Chromatin_primed;
#   discordant-down = Chromatin_primed members with rna_sig & rna_lfc<0
op <- cpl[chrom_score > 0]
op[, cat3 := fcase(
  class == "Coupled_up", "Concordant up",
  rna_sig == TRUE & rna_lfc < 0, "Discordant down",
  default = "Transcript unchanged")]
cat3.order <- c("Concordant up", "Discordant down", "Transcript unchanged")
cat3.pal <- c("Concordant up" = "#C0392B", "Discordant down" = "#6C3483",
              "Transcript unchanged" = "#E67E22")
bk <- op[, .N, by = .(celltype, cat3)]
bk[, frac := N / sum(N), by = celltype]
bk[, cat3 := factor(cat3, levels = cat3.order)]
tot <- op[, .(tot = .N), by = celltype]
lab.df <- merge(bk[cat3 == "Concordant up"], tot, by = "celltype")
p3 <- ggplot(bk[!is.na(cat3)], aes(celltype, frac, fill = cat3)) +
  geom_col(width = 0.72, colour = "grey25", linewidth = 0.25) +
  geom_text(aes(label = ifelse(cat3 == "Concordant up",
                               sprintf("%.1f%%", 100 * frac), "")),
            position = position_stack(vjust = 0.5), size = 3.1,
            colour = "white", fontface = "bold") +
  geom_text(aes(label = sprintf("n = %d", tot), x = celltype, y = -0.045),
            data = tot, inherit.aes = FALSE, size = 3.1, colour = "grey30") +
  scale_fill_manual(values = cat3.pal, name = NULL, breaks = cat3.order) +
  scale_y_continuous(labels = function(x) scales::percent(x),
                     expand = expansion(mult = c(0.07, 0))) +
  labs(x = NULL, y = "fraction of age-open-enhancer-linked genes",
       title = "Transcriptional outcome of age-open enhancers",
       subtitle = "Concordant up vs discordant down vs unchanged transcript") +
  theme_classic(11) + theme(axis.text.x = element_text(angle = 30, hjust = 1),
                            legend.position = "top",
                            plot.title = element_text(size = 11),
                            plot.subtitle = element_text(size = 9))
ggsave(file.path(pan.dir, "coupling_open_breakdown_600.png"), p3,
       width = 6.4, height = 4.2, dpi = DPI)
cat("4b-right done\n")
print(dcast(bk, celltype ~ cat3, value.var = "frac"))
