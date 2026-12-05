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
pa <- ggplot(pf, aes(lab, open_p05, fill = lab)) +
  geom_col(width = 0.62, fill = "#B22222", alpha = 0.85) +
  geom_text(aes(label = open_p05), vjust = -0.4, size = 3.3) +
  coord_cartesian(ylim = c(0, max(pf$open_p05) * 1.15)) +
  labs(title = "(a)  Age-open peaks vs support threshold",
       subtitle = "padj < 0.05 (single DA threshold); relaxing the support\nthreshold does not unlock more age-open peaks",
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
  annotate("text", x = 2.55, y = -log10(0.05), label = "p = 0.05", hjust = 1, vjust = -0.35,
           size = 2.7, colour = "grey35") +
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

# ---- (d) TSS-proximal peak-count fraction (descriptive QC) ----
tp <- read.csv(file.path(rev.dir, "anno/tss_proximal_peak_fraction.csv"))
tp$group <- factor(tp$group, levels = c("Young", "Aged"))
tp$fraction <- 100 * tp$tss_proximal_count_fraction
summ <- aggregate(fraction ~ group, tp, function(v) c(mean = mean(v), sd = sd(v)))
pd <- ggplot() +
  geom_errorbar(data = summ, aes(x = group, ymin = fraction[, "mean"] - fraction[, "sd"],
                                 ymax = fraction[, "mean"] + fraction[, "sd"], colour = group),
                width = 0.18, linewidth = 0.7) +
  geom_point(data = summ, aes(x = group, y = fraction[, "mean"], colour = group),
             size = 3.4, shape = 18) +
  geom_point(data = tp, aes(x = group, y = fraction), shape = 21,
             fill = "grey80", colour = "grey25", size = 2.6,
             position = position_dodge2(width = 0.35, padding = 0.35)) +
  scale_colour_manual(values = c(Young = "#5B8DB8", Aged = "#B22222"), name = NULL) +
  coord_cartesian(ylim = c(38, 70)) +
  labs(title = "(d)  TSS-proximal peak-count coverage",
       subtitle = "Fraction of peak counts within TSS +/- 2 kb per sample\n(descriptive; not the ENCODE TSS-enrichment score)",
       x = NULL, y = "Peak counts within TSS +/- 2 kb (%)") +
  theme_bw(base_size = 10) + theme(legend.position = "top", legend.text = element_text(size = 8))

# ---- (e) anchor-gene phase-proxy control ----
dg <- read.csv(file.path(rev.dir, "phase_donor_level_GSE268953.csv"))
dl <- read.csv(file.path(rev.dir, "phase_donor_level_Lai.csv"))
dl$group <- ifelse(dl$age >= 60, "Aged", "Young")
don <- rbind(data.frame(cohort = "GSE268953 FAP\n(5 v 5 donors)", group = dg$group, z = dg$anchor_proxy_z),
             data.frame(cohort = "Lai snRNA FAP\n(13 donors, 15-84 y)", group = dl$group, z = dl$anchor_proxy_z))
don$group <- factor(don$group, c("Young", "Aged"))
sm <- aggregate(z ~ cohort + group, don, function(v) c(mean = mean(v), sd = sd(v)))
plab <- data.frame(cohort = unique(don$cohort),
                   p = c("Wilcoxon p = 0.21 (ns)", "p = 0.037"))
pe1 <- ggplot() +
  geom_errorbar(data = sm, aes(x = cohort, ymin = z[, "mean"] - z[, "sd"], ymax = z[, "mean"] + z[, "sd"],
                               colour = group), position = position_dodge(0.5), width = 0.16, linewidth = 0.7) +
  geom_point(data = sm, aes(x = cohort, y = z[, "mean"], colour = group), shape = 18, size = 3.4,
             position = position_dodge(0.5)) +
  geom_point(data = don, aes(x = cohort, y = z, colour = group), shape = 21, fill = "grey80",
             colour = "grey25", size = 2.6, position = position_dodge2(width = 0.5, padding = 0.4)) +
  geom_text(data = plab, aes(x = cohort, y = max(don$z) + 0.55, label = p), size = 2.9, colour = "grey25") +
  scale_colour_manual(values = c(Young = "#5B8DB8", Aged = "#B22222"), name = NULL) +
  coord_cartesian(ylim = c(min(don$z) - 0.45, max(don$z) + 0.9)) +
  labs(title = "(e1)  Anchor-gene phase proxy: donor-level z",
       subtitle = "7 clock genes outside the collapsing module\n(ARNTL, NPAS2, CLOCK, PER2, CRY1, CRY2, CIART)",
       x = NULL, y = "Anchor-proxy z per donor") +
  theme_bw(base_size = 10) + theme(legend.position = "top", legend.text = element_text(size = 8))

pm <- data.frame(cohort = rep(c("GSE268953\n(5 v 5)", "Lai snRNA\n(13 donors)"), 2),
                 model = rep(c("age only", "age + anchor proxy"), each = 2),
                 p = c(5.518e-5, 2.869e-5, 4.256e-4, 2.1995e-4))
pe2 <- ggplot(pm, aes(cohort, -log10(p), fill = model)) +
  geom_col(position = position_dodge(0.7), width = 0.62, alpha = 0.9) +
  geom_hline(yintercept = -log10(0.05), linetype = 2, colour = "grey35") +
  geom_text(aes(label = sprintf("p = %.1e", p)), position = position_dodge(0.7), vjust = -0.35,
            size = 2.7, colour = "grey20") +
  scale_fill_manual(values = c("age only" = "#534AB7", "age + anchor proxy" = "#2E8B57"), name = NULL) +
  annotate("text", x = 2.55, y = -log10(0.05), label = "p = 0.05", hjust = 1, vjust = -0.35,
           size = 2.7, colour = "grey35") +
  coord_cartesian(ylim = c(0, max(-log10(pm$p)) * 1.3)) +
  labs(title = "(e2)  Repressor-module age effect after proxy adjustment",
       subtitle = "Dashed line: p = 0.05; both cohorts remain\nsignificant after adjustment",
       x = NULL, y = "-log10(p)") +
  theme_bw(base_size = 10) + theme(legend.position = "top", legend.text = element_text(size = 8))

p <- (((pa / pa2) | pb | pc | pd) / (pe1 | pe2)) +
  plot_annotation(tag_levels = NULL) & theme(plot.title = element_text(face = "bold", size = 10.5))
ggsave(file.path(out.dir, "figures/figS7_sensitivity_trio.png"), p,
       width = 17.5, height = 10.6, dpi = 300)
cat("saved figS7_sensitivity_trio.png\n")
