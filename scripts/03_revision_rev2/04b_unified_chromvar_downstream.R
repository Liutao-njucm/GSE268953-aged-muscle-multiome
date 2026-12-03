# ============================================================
# rev2 #4b: downstream re-analysis on UNIFIED chromVAR
#   1) CLOCK / ARNTL / AP-1 motif donor-level 5v5 tests in FAP
#      (original per-sample chromVAR: CLOCK deviation -0.02, p=0.85)
#   2) chromatin aging score with the SAME aging_TF_signature.csv
#      applied to the unified deviations -> per-cell-type donor
#      tests (original: FAP FDR = 0.39)
#   3) regenerate signature from unified deviations (secondary)
# Output: results/GSE268953/rev2/
# ============================================================
.libPaths(c("C:/Users/wang/R/win-library/4.5", .libPaths()))
suppressMessages({library(Matrix); library(matrixStats)})
proj <- "D:/workbuddy/outputs/2026-10-25-20-23-31"
out.dir <- file.path(proj, "results/GSE268953")
rev.dir <- file.path(out.dir, "rev2")
logf <- file(file.path(rev.dir, "log_04b_chromvar_downstream.txt"), open = "wt")
sink(logf, split = TRUE); sink(logf, type = "message")
t0 <- Sys.time(); cat("start:", format(t0), "\n")

dat <- readRDS(file.path(out.dir, "motif_activity_merged_unified.rds"))
z <- dat$z; meta <- dat$meta; motifs <- dat$motif
# drop motifs with zero variance across cells (scale -> NaN, poisons colMeans)
bad.motif <- rowSums(is.na(z)) > 0
cat("motifs with NaN in z (zero-variance):", sum(bad.motif), "of", nrow(z), "\n")
z <- z[!bad.motif, , drop = FALSE]
rownames(meta) <- meta$barcode          # align cell key with colnames(z)
stopifnot(setequal(colnames(z), rownames(meta)))
cat("unified deviations:", nrow(z), "motifs x", ncol(z), "cells\n")
grp_of <- function(s) ifelse(grepl("^Aged", as.character(s)), "Aged", "Young")

donor_means <- function(cells) {
  smp <- factor(meta$sample[cells])
  D <- sparseMatrix(i = seq_along(cells), j = as.integer(smp), x = 1,
                    dims = c(length(cells), nlevels(smp)))
  cnt <- Matrix::colSums(D)
  M <- as.matrix(z[, cells, drop = FALSE] %*% D)
  M <- sweep(M, 2, cnt, "/")
  colnames(M) <- levels(smp); M
}

# ---- 1) clock-family motif tests in FAP ----
fap.cells <- which(meta$celltype == "FAP")
Mfap <- donor_means(fap.cells)
g <- factor(grp_of(colnames(Mfap)), c("Young", "Aged"))
clock.ids <- c("MA0819.3", "MA0636.1", "MA0464.3", "MA0071.1", "MA0072.2",
               "MA1531.2", "MA1532.2", "MA0639.2", "MA0843.2", "MA0043.4",
               "MA0025.3", "MA0102.5", "MA0466.4", "MA0836.3")
clock.ids <- intersect(clock.ids, rownames(Mfap))
clock.res <- do.call(rbind, lapply(clock.ids, function(id) {
  x <- Mfap[id, ]
  tt <- t.test(x ~ g); ww <- wilcox.test(x ~ g, exact = FALSE)
  data.frame(motif = id, tf = NA, meanYoung = round(mean(x[g == "Young"]), 3),
             meanAged = round(mean(x[g == "Aged"]), 3),
             welch_p = signif(tt$p.value, 3), wilcoxon_p = signif(ww$p.value, 3))
}))
id2tf <- read.csv(file.path(out.dir, "motif_id_to_tf_name.csv"))
clock.res$tf <- id2tf$tf_name[match(clock.res$motif, id2tf$motif_id)]
cat("\n==== Clock/CEBP motif deviations in FAP (unified chromVAR, 5v5) ====\n")
print(clock.res, row.names = FALSE)
write.csv(clock.res, file.path(rev.dir, "unified_clock_motif_tests_FAP.csv"), row.names = FALSE)

# ---- 2) chromatin aging score with ORIGINAL signature ----
sig <- read.csv(file.path(out.dir, "aging_TF_signature.csv"), stringsAsFactors = FALSE)
id2tf <- read.csv(file.path(out.dir, "motif_id_to_tf_name.csv"))
sig.ids <- merge(sig, id2tf, by.x = "motif", by.y = "tf_name", all.x = TRUE)
# TF names map to motif IDs; keep all IDs per TF (a TF may have several PWMs)
up.ids  <- intersect(sig.ids$motif_id[sig.ids$direction == "up_in_Aged"],   rownames(z))
dn.ids  <- intersect(sig.ids$motif_id[sig.ids$direction == "down_in_Aged"], rownames(z))
cat("\nsignature TFs: up", sum(sig$direction == "up_in_Aged"),
    "| down", sum(sig$direction == "down_in_Aged"),
    "-> matched motif IDs: up", length(up.ids), "| down", length(dn.ids), "\n")
score <- as.numeric(colMeans(z[up.ids, , drop = FALSE]) - colMeans(z[dn.ids, , drop = FALSE]))
meta$score <- score[match(colnames(z), rownames(meta))]
ct.res <- do.call(rbind, lapply(sort(unique(meta$celltype)), function(ct) {
  sub <- meta[meta$celltype == ct, ]
  dn2 <- unique(sub$sample)
  if (length(dn2) < 6) return(NULL)
  ds <- sapply(dn2, function(d) mean(sub$score[sub$sample == d]))
  dg <- factor(grp_of(dn2), c("Young", "Aged"))
  if (any(table(dg) < 4)) return(NULL)
  tt <- t.test(ds ~ dg)
  data.frame(celltype = ct, meanYoung = round(mean(ds[dg == "Young"]), 3),
             meanAged = round(mean(ds[dg == "Aged"]), 3),
             delta = round(diff(tt$estimate), 3), p = signif(tt$p.value, 3))
}))
ct.res$padj <- signif(p.adjust(ct.res$p, "BH"), 3)
cat("\n==== Chromatin aging score by cell type (unified, original signature) ====\n")
print(ct.res, row.names = FALSE)
write.csv(ct.res, file.path(rev.dir, "unified_aging_score_by_celltype.csv"), row.names = FALSE)

# ---- 3) regenerate signature from unified deviations ----
donors <- colnames(Mfap)
donor.all <- unique(meta$sample)
dvd <- sapply(donor.all, function(d)
  Matrix::rowMeans(z[, meta$sample == d, drop = FALSE]))
gd <- factor(grp_of(donor.all), c("Young", "Aged"))
mr <- do.call(rbind, lapply(seq_len(nrow(dvd)), function(i) {
  x <- dvd[i, ]; tt <- t.test(x ~ gd)
  data.frame(motif = rownames(dvd)[i], diff = diff(tt$estimate), p = tt$p.value)
}))
mr$padj <- p.adjust(mr$p, "BH")
aging.up <- mr$motif[mr$padj < 0.05 & mr$diff > 0]
aging.dn <- mr$motif[mr$padj < 0.05 & mr$diff < 0]
cat("\nunified signature: up", length(aging.up), "| down", length(aging.dn), "\n")
write.csv(mr[order(mr$padj), ], file.path(rev.dir, "unified_motif_donor_tests_all.csv"), row.names = FALSE)
if (length(aging.up) == 0 && length(aging.dn) == 0) {
  # no motif survives BH -> report; secondary: top-40 by raw p (nominal)
  cat("No motif passes BH<0.05 at donor level under unified chromVAR.\n")
  cat("-> the original aging-TF signature does not regenerate; see donor tests csv.\n")
  cat("\nDONE (part 3 skipped: empty signature)\n")
  sink(); sink(type = "message")
  quit(save = "no", status = 0)
}
k <- 40
score2 <- as.numeric(colMeans(z[head(aging.up, k), , drop = FALSE]) -
                      colMeans(z[head(aging.dn, k), , drop = FALSE]))
meta$score2 <- score2[match(colnames(z), rownames(meta))]
ct2 <- do.call(rbind, lapply(sort(unique(meta$celltype)), function(ct) {
  sub <- meta[meta$celltype == ct, ]
  dn2 <- unique(sub$sample); if (length(dn2) < 6) return(NULL)
  ds <- sapply(dn2, function(d) mean(sub$score2[sub$sample == d]))
  dg <- factor(grp_of(dn2), c("Young", "Aged"))
  if (any(table(dg) < 4)) return(NULL)
  tt <- t.test(ds ~ dg)
  data.frame(celltype = ct, delta = round(diff(tt$estimate), 3), p = signif(tt$p.value, 3))
}))
ct2$padj <- signif(p.adjust(ct2$p, "BH"), 3)
cat("\n==== Chromatin aging score (unified, regenerated signature) ====\n")
print(ct2, row.names = FALSE)
write.csv(ct2, file.path(rev.dir, "unified_aging_score_regen_signature.csv"), row.names = FALSE)

cat("\nDONE:", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), "min\n")
sink(); sink(type = "message")
