# Validate C++ chromVAR kernel against the slow R reference on a few cells
.libPaths(c("C:/Users/wang/R/win-library/4.5", .libPaths()))
suppressMessages({
  library(Matrix); library(GenomicRanges); library(IRanges)
  library(SummarizedExperiment); library(Rcpp)
})
proj <- "D:/workbuddy/outputs/2026-10-25-20-23-31"
out.dir <- file.path(proj, "results/GSE268953")
tmp.dir <- file.path(out.dir, "atac_tmp_unified")
data.dir <- file.path(proj, "data/GSE268953")

sourceCpp(file.path(proj, "scripts_rev2", "chromvar_kernel.cpp"))

cons <- readRDS(file.path(tmp.dir, "common_peaks.rds"))
motif.ix <- readRDS(file.path(tmp.dir, "motif_ix_common60k.rds"))
bg <- readRDS(file.path(tmp.dir, "background_shared.rds"))
NBG <- 25L
nP <- length(cons)
bgm <- as.matrix(bg[, seq_len(NBG)]); storage.mode(bgm) <- "integer"

M <- as(assay(motif.ix, "motifMatches"), "CsparseMatrix")
motif.ids <- colnames(motif.ix); colnames(M) <- motif.ids
nM <- ncol(M)
Mp <- as.integer(M@p); Mi <- as.integer(M@i)

s <- "Young_1"; NCELL <- 40
meta <- read.csv(file.path(out.dir, "cell_metadata.csv"), stringsAsFactors = FALSE)
meta$bc <- sub("^[A-Za-z]+_[0-9]+_", "", meta$barcode)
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
agg <- as(A %*% cnt, "CsparseMatrix"); rm(A, ov, cnt); invisible(gc())
agg <- agg[, seq_len(NCELL)]

# ---- C++ kernel ----
t1 <- Sys.time()
dev.cpp <- chromvar_dev_kernel(Mp, Mi, as.vector(bgm),
                               as.integer(agg@p), as.integer(agg@i), as.numeric(agg@x),
                               as.integer(nP), as.integer(nM), as.integer(NBG))
t.cpp <- as.numeric(difftime(Sys.time(), t1, units = "secs"))

# ---- R reference (same math as v3 script) ----
t2 <- Sys.time()
aggD <- as.matrix(agg)
MD <- as.matrix(M)
obs <- crossprod(MD, aggD)
Ssum <- matrix(0, nM, NCELL); Ssq <- matrix(0, nM, NCELL)
for (b in seq_len(NBG)) {
  Sb <- crossprod(MD, aggD[bgm[, b], , drop = FALSE])
  Ssum <- Ssum + Sb; Ssq <- Ssq + Sb^2
}
expected <- Ssum / NBG
sd <- sqrt(pmax(Ssq / NBG - expected^2, 1e-12))
dev.r <- (obs - expected) / sd
t.r <- as.numeric(difftime(Sys.time(), t2, units = "secs"))

d <- max(abs(dev.cpp - dev.r))
cat("C++ kernel :", round(t.cpp, 2), "s for", NCELL, "cells\n")
cat("R reference:", round(t.r, 2), "s for", NCELL, "cells\n")
cat("max |diff| :", d, "\n")
if (d < 1e-6) cat("VALIDATION PASSED\n") else cat("VALIDATION FAILED\n")
