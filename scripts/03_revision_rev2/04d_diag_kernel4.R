.libPaths(c("C:/Users/wang/R/win-library/4.5", .libPaths()))
suppressMessages({ library(Matrix); library(Rcpp) })
proj <- "D:/workbuddy/outputs/2026-10-25-20-23-31"
tmp.dir <- file.path(proj, "results/GSE268953/atac_tmp_unified")
sourceCpp(file.path(proj, "scripts_rev2", "chromvar_kernel.cpp"))
bg <- readRDS(file.path(tmp.dir, "background_shared.rds"))
NBG <- 25L; nP <- nrow(bg)
bgm <- as.matrix(bg[, seq_len(NBG)]); storage.mode(bgm) <- "integer"
set.seed(42)
j0 <- as.integer(bgm[sample(1:nP, 1), 1])   # a peak that is some i's background
inv.cpp <- bg_inv_debug(as.vector(bgm), nP, NBG, j0 - 1L, 0L)
inv.r   <- which(bgm[, 1] == j0)
cat("j0:", j0, "\n")
cat("kernel inv len:", length(inv.cpp), "| R inv len:", length(inv.r), "\n")
cat("identical:", identical(sort(inv.cpp), sort(inv.r)), "\n")
