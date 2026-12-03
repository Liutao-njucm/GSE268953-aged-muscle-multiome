# ============================================================
# rev2 figure: Fig 2C REPLACEMENT - clock-factor chromatin
#   deviations (unified chromVAR) at donor level in FAP.
#   Replaces the withdrawn "chromatin aging score" panel:
#   NR1D1/NR1D2 up in Aged (p ~ 1e-4), PAR-bZIP downward trend,
#   CLOCK/RORA unchanged - the robust chromatin-level clock signal.
# Output: figures/fig2c_clock_deviation_unified.png (300 dpi)
# ============================================================
.libPaths(c("C:/Users/wang/R/win-library/4.5", .libPaths()))
suppressMessages({library(ggplot2); library(Matrix)})
proj <- "D:/workbuddy/outputs/2026-10-25-20-23-31"
out.dir <- file.path(proj, "results/GSE268953")

dat <- readRDS(file.path(out.dir, "motif_activity_merged_unified.rds"))
z <- dat$z; meta <- dat$meta
rownames(meta) <- meta$barcode
id2tf <- read.csv(file.path(out.dir, "motif_id_to_tf_name.csv"))

fap.idx <- which(meta$celltype == "FAP")
fap.cells <- rownames(meta)[fap.idx]
smp <- meta$sample[fap.idx]
 donors <- unique(smp)
# donor means of deviations per motif
D <- sparseMatrix(i = match(smp, donors), j = seq_along(smp), x = 1,
                  dims = c(length(donors), length(fap.cells)))
cnt <- Matrix::rowSums(D)
Mfap <- as.matrix(z[, fap.cells] %*% t(D)); Mfap <- sweep(Mfap, 2, cnt, "/")
colnames(Mfap) <- donors

fam.list <- list(
  NR1D1 = "MA1531.2", NR1D2 = "MA1532.2",
  CLOCK = "MA0819.3", RORA = "MA0071.1",
  DBP = "MA0639.2", TEF = "MA0843.2", HLF = "MA0043.4", NFIL3 = "MA0025.3")
fam.order <- names(fam.list)
grp <- factor(ifelse(grepl("^Aged", donors), "Aged", "Young"), c("Young", "Aged"))

plot.df <- do.call(rbind, lapply(fam.order, function(tf) {
  id <- fam.list[[tf]]
  v <- Mfap[id, ]
  data.frame(tf = tf, donor = donors, group = grp, devz = v)
}))
pvals <- sapply(fam.order, function(tf) t.test(Mfap[fam.list[[tf]], ] ~ grp)$p.value)
pvals <- p.adjust(pvals, "BH")
lab.df <- data.frame(tf = fam.order, p = pvals)
lab.df$plab <- ifelse(lab.df$p < 0.001, formatC(lab.df$p, format = "e", digits = 1),
                      ifelse(lab.df$p < 0.05, paste0("p=", round(lab.df$p, 3)), "ns"))

p <- ggplot(plot.df, aes(group, devz, fill = group)) +
  geom_boxplot(outlier.size = 0, alpha = 0.35, width = 0.55) +
  geom_jitter(size = 2, width = 0.12, colour = "grey15") +
  facet_wrap(~ factor(tf, levels = fam.order), nrow = 1) +
  scale_fill_manual(values = c(Young = "#4C9BE8", Aged = "#E8604C"), name = NULL) +
  geom_text(data = lab.df, aes(label = plab), x = 1.5, y = Inf, vjust = 1.6,
            size = 3.2, inherit.aes = FALSE) +
  labs(title = "Clock-factor chromatin deviations in FAP (unified chromVAR)",
       subtitle = "Donor means, 5 v 5; BH-adjusted Welch p; NR1D1/NR1D2 rise, CLOCK unchanged",
       x = NULL, y = "deviation z (donor mean)") +
  theme_bw(base_size = 11) +
  theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(),
        strip.background = element_blank(), strip.text = element_text(face = "bold"))
ggsave(file.path(out.dir, "figures/fig2c_clock_deviation_unified.png"), p,
       width = 10, height = 3.6, dpi = 300)
cat("saved fig2c_clock_deviation_unified.png\n")
print(lab.df)
