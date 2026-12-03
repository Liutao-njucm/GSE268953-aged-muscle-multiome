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
motif.ids <- colnames(motif.ix); nM <- ncol(M)
Mp <- as.integer(M@p); Mi <- as.integer(M@i)

set.seed(1)
agg <- sparseMatrix(i = sample(1:nP, 6000), j = rep(1:2, each = 3000),
                    x = rep(1:5, length.out = 6000), dims = c(nP, 2))
agg <- as(agg, "CsparseMatrix")
aggD <- as.matrix(agg); MD <- as.matrix(M)

dbg <- chromvar_debug_cell(Mp, Mi, as.vector(bgm),
                           as.integer(agg@p), as.integer(agg@i), as.numeric(agg@x),
                           as.integer(nP), as.integer(nM), as.integer(NBG), 0L)
obs.k <- dbg$obs; bg.k <- dbg$bg

obs.r <- as.numeric(crossprod(MD, aggD[, 1]))
cat("max|obs diff|:", max(abs(obs.k - obs.r)), "\n")

for (b in 1) {
  Sb.r <- as.numeric(crossprod(MD, aggD[bgm[, b], 1]))
  cat("max|bg", b, "diff|:", max(abs(bg.k[, b] - Sb.r)), "\n")
  bad <- which(abs(bg.k[, b] - Sb.r) > 1e-6)
  cat("n bad bg motifs:", length(bad), "\n")
  if (length(bad)) {
    m <- bad[1]
    Pm <- Mi[(Mp[m]+1):Mp[m+1]] + 1
    x1 <- as.numeric(aggD[, 1])
    cat("motif", motif.ids[m], "npeaks", length(Pm),
        "| R bg:", Sb.r[m], "| kernel bg:", bg.k[m, b], "\n")
    # kernel-logic emulation in R
    tb <- table(factor(bgm[Pm, b], levels = 1:nP))
    v.k <- sum(x1[as.integer(names(tb))] * as.numeric(tb))
    cat("R emulation of kernel logic:", v.k, "\n")
  }
}
