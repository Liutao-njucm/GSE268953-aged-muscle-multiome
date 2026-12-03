.libPaths(c("C:/Users/wang/R/win-library/4.5", .libPaths()))
suppressMessages({ library(Matrix); library(Rcpp) })
proj <- "D:/workbuddy/outputs/2026-10-25-20-23-31"
tmp.dir <- file.path(proj, "results/GSE268953/atac_tmp_unified")
sourceCpp(file.path(proj, "scripts_rev2", "chromvar_kernel.cpp"))
bg <- readRDS(file.path(tmp.dir, "background_shared.rds"))
NBG <- 25L; nP <- nrow(bg)
bgm <- as.matrix(bg[, seq_len(NBG)]); storage.mode(bgm) <- "integer"
set.seed(42)
j0 <- as.integer(bgm[sample(1:nP, 1), 1])
inv.cpp <- bg_inv_debug(as.vector(bgm), nP, NBG, j0 - 1L, 0L)
inv.r   <- which(bgm[, 1] == j0)
cat("kernel:", sort(inv.cpp), "\n")
cat("R     :", sort(inv.r), "\n")
# check a specific i: does bgm[i,1] == j0 for kernel's entries?
for (i in sort(inv.cpp)) cat("i =", i, "| bgm[i,1] =", bgm[i, 1], "\n")
