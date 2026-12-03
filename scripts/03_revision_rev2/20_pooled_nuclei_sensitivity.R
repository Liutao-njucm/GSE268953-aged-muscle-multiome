# ============================================================
# rev2 #20 (Reviewer 2, follow-up to Major comment 3):
#   "Pooled-nuclei" (merged-nuclei) group-level sensitivity.
#   Complements the tiered support sensitivity (script 03 /
#   Table S16): pools ALL FAP nuclei per group (young 5 donors
#   vs aged 5 donors) into one accessibility profile per group
#   over the FULL union peak set (283,971 regions), with NO
#   per-donor / support condition, and asks whether the age
#   signal persists and points in the same direction.
#   Nuclei are not independent -> no peak-level p-values; all
#   inference is (a) descriptive (pooled log2FC), (b) against
#   the main support-10 DA results, (c) donor-level (5v5
#   Wilcoxon on per-sample set accessibility).
# Output: results/GSE268953/rev2/pooled_nuclei_*.{csv,csv.gz}
# ============================================================
.libPaths(c("C:/Users/wang/R/win-library/4.5", .libPaths()))
suppressMessages({ library(Matrix) })
proj <- "D:/workbuddy/outputs/2026-10-25-20-23-31"
out.dir <- file.path(proj, "results/GSE268953")
rev.dir <- file.path(out.dir, "rev2")
logf <- file(file.path(rev.dir, "log_20_pooled_nuclei.txt"), open = "wt")
sink(logf, split = TRUE); sink(logf, type = "message")
t0 <- Sys.time(); cat("start:", format(t0), "\n")

samples <- c(paste0("Young_", 1:5), paste0("Aged_", 1:5))
young <- paste0("Young_", 1:5); aged <- paste0("Aged_", 1:5)

# ---- per-sample FAP pseudo-bulk over the union peak set ----
M <- NULL
for (s in samples) {
  o <- readRDS(file.path(out.dir, "atac_tmp", paste0("pb_", s, ".rds")))
  v <- as.numeric(o$pb[, "FAP"])
  M <- if (is.null(M)) matrix(v, ncol = 1) else cbind(M, v)
  rm(o); invisible(gc())
}
cons <- readRDS(file.path(out.dir, "consensus_peaks.rds"))
support <- readRDS(file.path(out.dir, "consensus_support.rds"))
pid <- paste0(as.character(GenomicRanges::seqnames(cons)), "-",
              GenomicRanges::start(cons), "-", GenomicRanges::end(cons))
rownames(M) <- pid; colnames(M) <- samples
cat("union peaks:", nrow(M), "x 10 donors (FAP counts)\n")

# ---- pooled-nuclei group profiles ----
tot.y <- sum(M[, young]); tot.a <- sum(M[, aged])
cat("pooled FAP counts: young", tot.y, "| aged", tot.a, "\n")
y.n <- rowSums(M[, young]) / tot.y * 1e7   # pooled CP10M
a.n <- rowSums(M[, aged])  / tot.a * 1e7
pooled.lfc <- log2((a.n + 0.5) / (y.n + 0.5))
names(pooled.lfc) <- pid

# per-sample CP10M (for donor-level set tests)
Ps <- sweep(M, 2, colSums(M), "/") * 1e7

# ---- main support-10 DA results (FAP) ----
da <- read.csv(file.path(out.dir, "DA_peaks_Aged_vs_Young_by_celltype.csv"),
               stringsAsFactors = FALSE)
fap <- da[da$celltype == "FAP", ]
stopifnot(all(fap$peak_id %in% pid))
tested10 <- fap$peak_id[fap$padj < 0.05 | fap$pvalue > 0]   # all tested (45,684)
tested10 <- unique(fap$peak_id)
sig <- fap$padj < 0.05
sig[is.na(sig)] <- FALSE
open.sig  <- fap$peak_id[sig & fap$log2FoldChange > 0]
closed.sig <- fap$peak_id[sig & fap$log2FoldChange < 0]
cat("main FAP: tested", length(tested10), "| sig", sum(sig),
    "| open", length(open.sig), "| closed", length(closed.sig), "\n")

ix <- match(tested10, pid)
pl <- pooled.lfc[ix]
ml <- setNames(fap$log2FoldChange, fap$peak_id)[tested10]

# 1) concordance with main LFC (tested support-10 peaks)
ct <- cor.test(ml, pl, method = "spearman", na.action = "na.omit")
cat(sprintf("Spearman(main LFC, pooled L2FC) = %.3f, p = %.2e\n",
            ct$estimate, ct$p.value))

# 2) age-open set direction under pooling
wo <- wilcox.test(pl[open.sig], pl[setdiff(tested10, open.sig)],
                  alternative = "greater")$p.value
wcl <- wilcox.test(pl[closed.sig], pl[setdiff(tested10, closed.sig)],
                   alternative = "less")$p.value
open.stats <- c(n = length(open.sig),
                frac_pooled_pos = mean(pl[open.sig] > 0),
                median_pooled = median(pl[open.sig]),
                mwu_p = wo)
closed.stats <- c(n = length(closed.sig),
                  frac_pooled_pos = mean(pl[closed.sig] > 0),
                  median_pooled = median(pl[closed.sig]),
                  mwu_p = wcl)
cat("age-open  under pooling:", round(open.stats, 4), "\n")
cat("age-closed under pooling:", round(closed.stats, 4), "\n")

# 3) donor-level 5v5 test of the age-open set signature
set.acc <- colMeans(Ps[ix[match(open.sig, tested10)], , drop = FALSE])
w <- wilcox.test(set.acc[aged], set.acc[young], alternative = "greater")
cat("donor-level set accessibility aged vs young: p =",
    signif(w$p.value, 3), "| medians",
    round(median(set.acc[aged]), 2), "vs", round(median(set.acc[young]), 2), "\n")

# 4) support-stratified pooled signal (no detection condition)
tiers <- list("support=10" = support == 10, "support=9-8" = support >= 8 & support <= 9,
              "support=7-6" = support >= 6 & support <= 7,
              "support=5-4" = support >= 4 & support <= 5,
              "support=3-2" = support >= 2 & support <= 3,
              "support=1"   = support == 1)
tier.res <- do.call(rbind, lapply(names(tiers), function(nm) {
  i2 <- which(tiers[[nm]])
  v <- pooled.lfc[i2]
  data.frame(tier = nm, n_peaks = length(v),
             frac_pooled_open = round(mean(v > 0), 3),
             frac_pooled_open_gt1 = round(mean(v > 1), 3),
             median_pooled_l2fc = round(median(v), 3),
             mean_pooled_l2fc = round(mean(v), 3))
}))
print(tier.res, row.names = FALSE)

# 5) summary data.frame
summ <- data.frame(
  metric = c("union_peaks", "pooled_counts_young", "pooled_counts_aged",
             "spearman_main_vs_pooled", "spearman_p",
             "ageopen_n", "ageopen_frac_pooled_pos", "ageopen_median_pooled_l2fc", "ageopen_mwu_p",
             "ageclosed_n", "ageclosed_frac_pooled_pos", "ageclosed_median_pooled_l2fc", "ageclosed_mwu_p",
             "ageopen_set_donor_wilcoxon_p", "ageopen_set_median_aged", "ageopen_set_median_young"),
  value = c(nrow(M), tot.y, tot.a,
            round(ct$estimate, 3), signif(ct$p.value, 3),
            open.stats, closed.stats,
            signif(w$p.value, 3),
            round(median(set.acc[aged]), 2), round(median(set.acc[young]), 2)))
write.csv(summ, file.path(rev.dir, "pooled_nuclei_summary.csv"), row.names = FALSE)
write.csv(tier.res, file.path(rev.dir, "pooled_by_support_tier.csv"), row.names = FALSE)

# per-peak pooled log2FC over the full union (for Table S16b)
out <- data.frame(peak_id = pid, support = support,
                  pooled_counts_young_CP10M = round(y.n, 3),
                  pooled_counts_aged_CP10M = round(a.n, 3),
                  pooled_log2FC = round(pooled.lfc, 3),
                  main_FAP_log2FC = NA, main_FAP_padj = NA)
mi <- match(fap$peak_id, pid)
out$main_FAP_log2FC[mi] <- round(fap$log2FoldChange, 3)
out$main_FAP_padj[mi] <- signif(fap$padj, 3)
data.table::fwrite(out, file.path(rev.dir, "pooled_log2FC_union_peaks.csv.gz"),
                   compress = "gzip")
cat("wrote per-peak table:", nrow(out), "rows\n")
cat("\nDONE:", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), "min\n")
sink(); sink(type = "message")
