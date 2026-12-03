# ============================================================
# rev2 #4 (v4): unified chromVAR - Rcpp C++ kernel
#   chromVAR::computeDeviations deadlocks (TBB) in this env and the
#   dense-BLAS R re-implementation was too slow (5.8 min/bg iter).
#   This version computes IDENTICAL deviations with a C++ kernel
#   exploiting per-cell sparsity (~6.5k nonzero peaks per cell):
#     observed_m,c = sum_{i in P_m} cnt[i,c]
#     bg_m,b,c     = sum_{i in P_m} cnt[bg[i,b], c]
#     dev_m,c      = (obs - mean_b) / sd_b      (sd floored at 1e-12)
#   Shared background sets + single common peak set for all samples.
# Output: motif_activity_merged_unified.rds (same structure as original)
# ============================================================
.libPaths(c("C:/Users/wang/R/win-library/4.5", .libPaths()))
suppressMessages({
  library(Matrix); library(chromVAR); library(motifmatchr)
  library(JASPAR2024); library(TFBSTools)
  library(BSgenome.Hsapiens.UCSC.hg38); library(DBI); library(RSQLite)
  library(GenomicRanges); library(IRanges); library(SummarizedExperiment)
  library(GenomeInfoDb); library(Rcpp)
})
proj <- "D:/workbuddy/outputs/2026-10-25-20-23-31"
out.dir <- file.path(proj, "results/GSE268953")
rev.dir <- file.path(out.dir, "rev2")
tmp.dir <- file.path(out.dir, "atac_tmp_unified")
logf <- file(file.path(rev.dir, "log_04_cpp.txt"), open = "wt")
sink(logf, split = TRUE); sink(logf, type = "message")
t0 <- Sys.time(); cat("start:", format(t0), "\n")

sourceCpp(file.path(proj, "scripts_rev2", "chromvar_kernel.cpp"))
cat("C++ kernel compiled OK\n")

samples <- c(paste0("Young_", 1:5), paste0("Aged_", 1:5))
meta <- read.csv(file.path(out.dir, "cell_metadata.csv"), stringsAsFactors = FALSE)
meta$bc <- sub("^[A-Za-z]+_[0-9]+_", "", meta$barcode)
data.dir <- file.path(proj, "data/GSE268953")

cons <- readRDS(file.path(tmp.dir, "common_peaks.rds"))
motif.ix <- readRDS(file.path(tmp.dir, "motif_ix_common60k.rds"))
bg.all <- readRDS(file.path(tmp.dir, "background_shared.rds"))
NBG <- 25L                       # same as original 05f (niterations = 25)
nP <- length(cons)
bg <- as.matrix(bg.all[, seq_len(NBG)])
storage.mode(bg) <- "integer"
stopifnot(nrow(bg) == nP, all(bg >= 1), all(bg <= nP))
cat("common peaks:", nP, "| motifs:", dim(motif.ix)[2],
    "| bg sets used:", NBG, "of", ncol(bg.all), "\n")

M <- as(assay(motif.ix, "motifMatches"), "CsparseMatrix")   # peaks x motifs
motif.ids <- colnames(motif.ix)
colnames(M) <- motif.ids
stopifnot(!any(is.na(motif.ids)), length(motif.ids) == ncol(M))
nM <- ncol(M)
cat("motif incidence entries:", length(M@x), "\n")
Mp <- as.integer(M@p); Mi <- as.integer(M@i)
rm(M, motif.ix); invisible(gc())

for (s in samples) {
  out.f <- file.path(tmp.dir, paste0("devu_", s, ".rds"))
  if (file.exists(out.f)) { cat(s, "already done, skip\n"); next }
  t.s <- Sys.time()
  f <- read.delim(gzfile(file.path(data.dir, paste0("GSE268953_", s, "_features.tsv.gz"))),
                  header = FALSE, stringsAsFactors = FALSE)
  peak.rows <- which(f$V3 == "Peaks")
  pk.all <- GRanges(f$V4[peak.rows], IRanges(f$V5[peak.rows], f$V6[peak.rows]))
  bcs <- readLines(gzfile(file.path(data.dir, paste0("GSE268953_", s, "_barcodes.tsv.gz"))))
  m0 <- Matrix::readMM(gzfile(file.path(data.dir, paste0("GSE268953_", s, "_matrix.mtx.gz"))))
  keep.bc <- meta$bc[meta$sample == s]
  j <- match(keep.bc, bcs); ok <- !is.na(j)
  m0 <- m0[, j[ok], drop = FALSE]
  cnt <- as(m0[peak.rows, , drop = FALSE], "CsparseMatrix"); rm(m0); invisible(gc())
  kin <- as.character(seqnames(pk.all)) %in% paste0("chr", c(1:22, "X", "Y"))
  cnt <- cnt[kin, , drop = FALSE]; pk <- pk.all[kin]
  ov <- findOverlaps(pk, cons)
  A <- sparseMatrix(i = subjectHits(ov), j = queryHits(ov), x = 1,
                    dims = c(length(cons), length(pk)))
  agg <- as(A %*% cnt, "CsparseMatrix"); rm(A, ov, cnt, pk.all, pk); invisible(gc())
  colnames(agg) <- paste(s, keep.bc[ok], sep = "_")
  cat(s, "cells:", ncol(agg), "| peaks:", nrow(agg), "| agg nnz:",
      length(agg@x), "\n"); flush.console()

  dev <- chromvar_dev_kernel(Mp, Mi, as.vector(bg),
                             as.integer(agg@p), as.integer(agg@i), as.numeric(agg@x),
                             as.integer(nP), as.integer(nM), as.integer(NBG))
  devz <- t(scale(t(dev)))
  rownames(devz) <- motif.ids
  colnames(devz) <- colnames(agg)
  saveRDS(list(dev = devz), out.f)
  cat(s, "DONE:", nrow(devz), "motifs x", ncol(devz), "cells | elapsed",
      round(as.numeric(difftime(Sys.time(), t.s, units = "mins")), 1), "min\n"); flush.console()
  rm(agg, dev, devz); invisible(gc())
}

# ---- merge ----
dev.list <- list(); motif.ids <- NULL
for (s in samples) {
  o <- readRDS(file.path(tmp.dir, paste0("devu_", s, ".rds")))
  if (is.null(motif.ids)) motif.ids <- rownames(o$dev)
  stopifnot(identical(rownames(o$dev), motif.ids))
  dev.list[[s]] <- o$dev[motif.ids, , drop = FALSE]
  rm(o); invisible(gc())
}
dev.all <- do.call(cbind, dev.list)
cat("merged:", nrow(dev.all), "motifs x", ncol(dev.all), "cells\n")
idx <- match(colnames(dev.all), meta$barcode)
stopifnot(!any(is.na(idx)))
meta.m <- meta[idx, ]
z.all <- t(scale(t(dev.all)))
saveRDS(list(z = z.all, dev = dev.all, motif = motif.ids, meta = meta.m),
        file.path(out.dir, "motif_activity_merged_unified.rds"))
cat("saved motif_activity_merged_unified.rds\n")
cat("DONE:", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), "min\n")
sink(); sink(type = "message")
