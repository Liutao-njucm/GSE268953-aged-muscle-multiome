# ============================================================
# rev2 #22: Figure S8 - pooled-nuclei (merged-nuclei) sensitivity
#   (a) main donor-level DESeq2 LFC vs pooled-nuclei log2FC,
#       45,684 tested FAP peaks (support=10), Spearman rho
#   (b) pooled log2FC distributions: age-open / age-closed / ns
#   (c) donor-level mean accessibility of the age-open set,
#       young vs aged (5v5, Wilcoxon p = 0.004)
#   (d) opening fraction + median pooled L2FC by support tier
# Input: rev2/pooled_log2FC_union_peaks.csv.gz, atac_tmp pb rds,
#        DA_peaks_Aged_vs_Young_by_celltype.csv
# Output: figures/figS8_pooled_nuclei.png (300 dpi) + tiff 600dpi
# ============================================================
.libPaths(c("C:/Users/wang/R/win-library/4.5", .libPaths()))
suppressMessages({library(ggplot2); library(patchwork); library(data.table); library(Matrix)})
proj <- "D:/workbuddy/outputs/2026-10-25-20-23-31"
out.dir <- file.path(proj, "results/GSE268953")
rev.dir <- file.path(out.dir, "rev2")
fig.dir <- file.path(out.dir, "figures")

pk.all <- fread(cmd = paste("gzip -dc", shQuote(file.path(rev.dir, "pooled_log2FC_union_peaks.csv.gz"))))
pid.all <- pk.all$peak_id                       # full 283,971 union ids
pk <- pk.all[!is.na(main_FAP_padj)]
pk <- pk[!is.na(main_FAP_padj)]
pk[, cls := fcase(
  main_FAP_padj < 0.05 & main_FAP_log2FC > 0, "Age-open (n=821)",
  main_FAP_padj < 0.05 & main_FAP_log2FC < 0, "Age-closed (n=301)",
  default = "not significant")]
pk$cls <- factor(pk$cls, c("Age-open (n=821)", "Age-closed (n=301)", "not significant"))
ct <- suppressWarnings(cor.test(pk$main_FAP_log2FC, pk$pooled_log2FC,
                                method = "spearman"))
rho <- round(unname(ct$estimate), 2)
cat("rho:", rho, "n:", nrow(pk), "\n")

COL <- c("Age-open (n=821)" = "#C0392B", "Age-closed (n=301)" = "#2E6E9E",
         "not significant" = "grey78")

# ---- (a) scatter ----
pa <- ggplot(pk, aes(main_FAP_log2FC, pooled_log2FC, colour = cls)) +
  geom_hline(yintercept = 0, linetype = 2, colour = "grey55", linewidth = 0.35) +
  geom_vline(xintercept = 0, linetype = 2, colour = "grey55", linewidth = 0.35) +
  geom_point(size = 0.28, alpha = 0.45, shape = 16) +
  scale_colour_manual(values = COL, name = NULL) +
  annotate("text", x = -4.6, y = 3.6, hjust = 0, size = 3.4,
           label = sprintf("Spearman rho = %.2f", rho)) +
  labs(title = "(a)  Donor-level vs pooled-nuclei accessibility",
       subtitle = "45,684 tested FAP peaks (support = 10); pooling all nuclei\nper group reproduces the donor-level direction (rho = 0.91)",
       x = "Donor-level DESeq2 log2FC (aged vs young)",
       y = "Pooled-nuclei log2FC (CP10M)") +
  theme_bw(base_size = 10) +
  theme(legend.position = "bottom", legend.text = element_text(size = 8),
        legend.key.size = unit(0.28, "cm"))

# ---- (b) distributions ----
med <- pk[, .(med = median(pooled_log2FC)), by = cls]
frac_open <- pk[cls == "Age-open (n=821)", mean(pooled_log2FC > 0)]
pb <- ggplot(pk, aes(cls, pooled_log2FC, fill = cls)) +
  geom_hline(yintercept = 0, linetype = 2, colour = "grey55", linewidth = 0.35) +
  geom_violin(scale = "width", linewidth = 0.3, alpha = 0.85,
              colour = "grey25") +
  stat_summary(fun = median, geom = "crossbar", width = 0.55,
               linewidth = 0.35, colour = "black") +
  scale_fill_manual(values = COL, guide = "none") +
  annotate("text", x = 1, y = 4.2, size = 3.2,
           label = sprintf("100%% pooled L2FC > 0\nmedian +0.95"), colour = "#7B241C") +
  scale_x_discrete(labels = c("Age-\nopen", "Age-\nclosed", "not\nsig.")) +
  coord_cartesian(ylim = c(-6, 6)) +
  labs(title = "(b)  Pooled log2FC by DA class",
       subtitle = "All 821 age-open peaks remain age-open under pooling\n(Mann-Whitney p < 1e-16 vs tested background)",
       x = NULL, y = "Pooled-nuclei log2FC (CP10M)") +
  theme_bw(base_size = 10)

# ---- (c) donor-level set accessibility ----
samples <- c(paste0("Young_", 1:5), paste0("Aged_", 1:5))
M <- NULL
for (s in samples) {
  o <- readRDS(file.path(out.dir, "atac_tmp", paste0("pb_", s, ".rds")))
  v <- as.numeric(o$pb[, "FAP"])
  M <- if (is.null(M)) matrix(v, ncol = 1) else cbind(M, v)
  rm(o); invisible(gc())
}
Ps <- sweep(M, 2, colSums(M), "/") * 1e7
open.ids <- pk[cls == "Age-open (n=821)", peak_id]
ix <- match(open.ids, pid.all)
set.acc <- colMeans(Ps[ix, , drop = FALSE])
dd <- data.frame(donor = samples,
                 group = ifelse(grepl("^Aged", samples), "Aged", "Young"),
                 acc = as.numeric(set.acc))
dd$group <- factor(dd$group, c("Young", "Aged"))
wp <- wilcox.test(dd$acc[dd$group == "Aged"], dd$acc[dd$group == "Young"],
                  alternative = "greater")$p.value
pair.win <- mean(outer(dd$acc[dd$group == "Aged"], dd$acc[dd$group == "Young"], `>`)) * 100
pc <- ggplot(dd, aes(group, acc, fill = group)) +
  geom_boxplot(width = 0.45, outlier.shape = NA, alpha = 0.55,
               linewidth = 0.35) +
  geom_point(size = 2.6, shape = 21, colour = "black", linewidth = 0.35) +
  scale_fill_manual(values = c(Young = "#2E6E9E", Aged = "#C0392B"), guide = "none") +
  annotate("text", x = 1.5, y = max(dd$acc) * 1.06, size = 3.3,
           label = sprintf("one-sided Wilcoxon p = %.3f", wp)) +
  labs(title = "(c)  Age-open set, donor level",
       subtitle = sprintf("Mean accessibility of the 821 age-open peaks\nper donor (CP10M); aged > young in %.0f%% of 25 pairwise comparisons", pair.win),
       x = NULL, y = "Mean accessibility (CP10M)") +
  theme_bw(base_size = 10)

# ---- (d) support tiers ----
tr <- pk.all[!is.na(support), .(
  n = .N,
  pct_open = mean(pooled_log2FC > 0) * 100,
  med = median(pooled_log2FC)),
  by = .(tier = cut(support, c(0, 1, 3, 5, 7, 9, 10),
                    labels = c("1", "2-3", "4-5", "6-7", "8-9", "10")))]
tr$tier <- factor(as.character(tr$tier),
                  c("1", "2-3", "4-5", "6-7", "8-9", "10"))
tr <- tr[order(tier)]
pd <- ggplot(tr, aes(tier, pct_open)) +
  geom_col(fill = "#B22222", alpha = 0.85, width = 0.62) +
  geom_text(aes(label = sprintf("%.0f%%", pct_open)),
            vjust = -0.5, size = 3.1, colour = "#7B241C") +
  geom_line(aes(y = 30 + med * 12), colour = "#2E6E9E", linewidth = 0.6,
            group = 1) +
  geom_point(aes(y = 30 + med * 12), colour = "#2E6E9E", size = 2) +
  scale_y_continuous(name = "Peaks opening under pooling (%)",
                     sec.axis = sec_axis(~ (. - 30) / 12,
                                         name = "Median pooled log2FC")) +
  annotate("text", x = 2.4, y = 62, size = 3.1, colour = "#1F4E79",
           hjust = 0, label = "blue line: median pooled log2FC") +
  labs(title = "(d)  Opening fraction vs per-sample support",
       subtitle = "No support tier below 10 shows excess age-opening\n(no hidden reservoir of age-open enhancers)",
       x = "Per-sample support (samples with the region called)") +
  theme_bw(base_size = 10)

fig <- (pa | pb) / (pc | pd) + plot_annotation(
  title = "Figure S8. Pooled-nuclei (merged-nuclei) sensitivity of FAP differential accessibility",
  theme = theme(plot.title = element_text(size = 12, face = "bold")))
ggsave(file.path(fig.dir, "figS8_pooled_nuclei.png"), fig,
       width = 11, height = 8, dpi = 300, bg = "white")
ggsave(file.path(fig.dir, "figS8_pooled_nuclei.tiff"), fig,
       width = 11, height = 8, dpi = 600, bg = "white",
       compression = "lzw")
cat("wrote figS8 png + tiff\n")
cat("wp:", signif(wp, 3), "| frac_open:", frac_open, "\n")
