# ============================================================
# rev2 figure: NEW Fig S7 - sensitivity analysis trio
#   (a) peak support threshold tiers: open/closed DA peaks + primed %,
#   (b) NR1D1/ARNTL-ratio phase adjustment: module age effect before/after,
#   (c) unified chromVAR chromatin aging score: no cell type significant.
# Output: figures/figS7_sensitivity_trio.png (300 dpi)
# ============================================================
.libPaths(c("C:/Users/wang/R/win-library/4.5", .libPaths()))
suppressMessages({library(ggplot2); library(patchwork)})
proj <- "D:/workbuddy/outputs/2026-10-25-20-23-31"
out.dir <- file.path(proj, "results/GSE268953")
rev.dir <- file.path(out.dir, "rev2")

# ---- (a) peak tiers ----
pf <- read.csv(file.path(rev.dir, "peakfilter_DA_counts_by_tier.csv"))
pf$lab <- factor(paste0("support >= ", pf$tier), levels = paste0("support >= ", sort(pf$tier, decreasing = TRUE)))
cp <- read.csv(file.path(rev.dir, "peakfilter_coupling_by_tier.csv"))
primed.pct <- do.call(rbind, lapply(split(cp, cp$tier), function(d)
  data.frame(tier = d$tier[1], pct = 100 * mean(d$class == "Chromatin_primed"))))
primed.pct$lab <- factor(paste0("support >= ", primed.pct$tier), levels = paste0("support >= ", sort(primed.pct$tier, decreasing = TRUE)))
pa <- ggplot(pf, aes(lab, open_LFC1, fill = lab)) +
  geom_col(width = 0.62, fill = "#B22222", alpha = 0.85) +
  geom_text(aes(label = open_LFC1), vjust = -0.4, size = 3.3) +
  coord_cartesian(ylim = c(0, max(pf$open_LFC1) * 1.15)) +
  labs(title = "(a)  Age-open peaks vs support threshold",
       subtitle = "|LFC| > 1, padj < 0.05; relaxing the threshold\ndoes not unlock more age-open peaks",
       x = NULL, y = "Age-open peaks in FAP") +
  theme_bw(base_size = 10) + theme(legend.position = "none",
  axis.text.x = element_text(angle = 25, hjust = 1))
pa2 <- ggplot(primed.pct, aes(lab, pct)) +
  geom_col(width = 0.62, fill = "#5B8DB8", alpha = 0.9) +
  geom_text(aes(label = sprintf("%.0f%%", pct)), vjust = -0.4, size = 3.3) +
  coord_cartesian(ylim = c(0, 105)) +
  labs(title = NULL, x = NULL, y = "'Primed' among linked genes (%)") +
  theme_bw(base_size = 10) + theme(legend.position = "none",
  axis.text.x = element_text(angle = 25, hjust = 1))

# ---- (b) phase adjustment ----
ph <- read.csv(file.path(rev.dir, "phase_ratio_adjustment.csv"), row.names = 1)
phl <- data.frame(cohort = c("GSE268953\n(5v5)", "Lai snRNA\n(13 donors)"),
                  unadj = ph$module_age_p_unadj, adj = ph$module_age_p_adj_ratio)
phm <- data.frame(cohort = rep(phl$cohort, 2),
                  model = rep(c("age only", "age + NR1D1/ARNTL ratio"), each = 2),
                  p = c(phl$unadj, phl$adj))
pb <- ggplot(phm, aes(cohort, -log10(p), fill = model)) +
  geom_col(position = position_dodge(0.7), width = 0.62, alpha = 0.9) +
  geom_hline(yintercept = -log10(0.05), linetype = 2, colour = "grey35") +
  scale_fill_manual(values = c("age only" = "#534AB7", "age + NR1D1/ARNTL ratio" = "#D85A30"), name = NULL) +
  labs(title = "(b)  Repressor-module age effect survives phase adjustment",
       subtitle = "Dashed line: p = 0.05; both cohorts remain significant after adjustment",
       x = NULL, y = "-log10(p)") +
  theme_bw(base_size = 10) + theme(axis.text.x = element_text(size = 8.5))

# ---- (c) unified aging score ----
ua <- read.csv(file.path(rev.dir, "unified_aging_score_by_celltype.csv"))
ua$celltype <- factor(ua$celltype, levels = ua$celltype[order(ua$delta)])
pc <- ggplot(ua, aes(celltype, delta)) +
  geom_hline(yintercept = 0, linetype = 2, colour = "grey40") +
  geom_point(aes(colour = padj < 0.05), size = 3.2) +
  scale_colour_manual(values = c(`TRUE` = "#C0392B", `FALSE` = "grey45"),
                      labels = c(`TRUE` = "BH < 0.05", `FALSE` = "ns"), name = NULL) +
  geom_text(aes(label = sprintf("p=%.2f", p)), vjust = -1.1, size = 2.6, colour = "grey25") +
  coord_cartesian(ylim = c(min(ua$delta) - 0.12, max(ua$delta) + 0.18)) +
  labs(title = "(c)  Aging score under unified chromVAR",
       subtitle = "Original signature on unified deviations;\nno cell type significant (min padj = 0.55)",
       x = NULL, y = "Aged - Young score delta") +
  theme_bw(base_size = 10) + theme(axis.text.x = element_text(angle = 35, hjust = 1), legend.position = "top")

p <- ((pa / pa2) | pb | pc) +
  plot_annotation(tag_levels = NULL) & theme(plot.title = element_text(face = "bold", size = 10.5))
ggsave(file.path(out.dir, "figures/figS7_sensitivity_trio.png"), p,
       width = 13.5, height = 8, dpi = 300)
cat("saved figS7_sensitivity_trio.png\n")
