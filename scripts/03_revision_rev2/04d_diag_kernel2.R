# Diagnose kernel mismatch step by step
.libPaths(c("C:/Users/wang/R/win-library/4.5", .libPaths()))
suppressMessages({ library(Matrix); library(Rcpp); library(SummarizedExperiment) })
proj <- "D:/workbuddy/outputs/2026-10-25-20-23-31"
tmp.dir <- file.path(proj, "results/GSE268953/atac_tmp_unified")
sourceCpp(file.path(proj, "scripts_rev2", "chromvar_kernel.cpp"))

cons <- readRDS(file.path(tmp.dir, "common_peaks.rds"))
motif.ix <- readRDS(file.path(tmp.dir, "motif_ix_common60k.rds"))
bg <- readRDS(file.path(tmp.dir, "background_shared.rds"))
NBG <- 25L; nP <- length(cons)
bgm <- as.matrix(bg[, seq_len(NBG)]); storage.mode(bgm) <- "integer"

M <- as(assay(motif.ix, "motifMatches"), "CsparseMatrix")
motif.ids <- colnames(motif.ix); colnames(M) <- motif.ids
nM <- ncol(M)
Mp <- as.integer(M@p); Mi <- as.integer(M@i)

# tiny fake agg: nP x 2 cells, deterministic
set.seed(1)
agg <- sparseMatrix(i = sample(1:nP, 6000), j = rep(1:2, each = 3000),
                    x = rep(1:5, length.out = 6000), dims = c(nP, 2))
agg <- as(agg, "CsparseMatrix")

# C++ kernel
dev.cpp <- chromvar_dev_kernel(Mp, Mi, as.vector(bgm),
                               as.integer(agg@p), as.integer(agg@i), as.numeric(agg@x),
                               as.integer(nP), as.integer(nM), as.integer(NBG))

# R reference
aggD <- as.matrix(agg); MD <- as.matrix(M)
obs <- crossprod(MD, aggD)
Ssum <- matrix(0, nM, 2); Ssq <- matrix(0, nM, 2)
for (b in seq_len(NBG)) {
  Sb <- crossprod(MD, aggD[bgm[, b], , drop = FALSE])
  Ssum <- Ssum + Sb; Ssq <- Ssq + Sb^2
}
expected <- Ssum / NBG
sdm <- sqrt(pmax(Ssq / NBG - expected^2, 1e-12))
dev.r <- (obs - expected) / sdm

cat("max|diff| all:", max(abs(dev.cpp - dev.r)), "\n")
cat("cor:", cor(as.vector(dev.cpp), as.vector(dev.r)), "\n")
# which motifs differ for cell 1?
d1 <- abs(dev.cpp[, 1] - dev.r[, 1])
bad <- which(d1 > 1e-6)
cat("n bad motifs (cell1):", length(bad), "of", nM, "\n")
if (length(bad) > 0) {
  m <- bad[1]
  cat("motif:", motif.ids[m], "| cpp:", dev.cpp[m,1], "| r:", dev.r[m,1], "\n")
  Pm <- Mi[(Mp[m]+1):Mp[m+1]] + 1   # 1-based peaks of motif m
  cat("n peaks in motif:", length(Pm), "\n")
  o.r <- sum(aggD[Pm, 1]); cat("obs R:", o.r, "\n")
  # manual bg sums for b=1..3
  for (b in 1:3) {
    v.r <- sum(aggD[bgm[Pm, b], 1])
    cat("bg", b, "R:", v.r, "\n")
  }
  # kernel-side check of obs via CSR
  cntD <- as.numeric(aggD[, 1])
  o.k <- 0
  for (i in Pm) o.k <- o.k + cntD[i]
  cat("obs manual-kernel-logic:", o.k, "\n")
}

# ---- compare full obs and bg sums between logics ----
cat("\n--- full obs comparison ---\n")
obs.k <- rep(0, nM)
nzc <- which(aggD[,1] != 0)
# peak->motif CSR in R
pmL <- split(rep(1:nM, times = diff(Mp)), unlist(lapply(1:nM, function(m) Mi[(Mp[m]+1):Mp[m+1]]+1)))
