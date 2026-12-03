# Diagnose kernel mismatch: compare obs and per-bg sums component-wise
.libPaths(c("C:/Users/wang/R/win-library/4.5", .libPaths()))
suppressMessages({ library(Matrix); library(Rcpp) })
proj <- "D:/workbuddy/outputs/2026-10-25-20-23-31"
tmp.dir <- file.path(proj, "results/GSE268953/atac_tmp_unified")

sourceCpp(file.path(proj, "scripts_rev2", "chromvar_kernel.cpp"))

bg <- readRDS(file.path(tmp.dir, "background_shared.rds"))
cat("bg class:", class(bg), "| dim:", dim(bg), "| storage:", storage.mode(bg), "\n")
print(bg[1:5, 1:3])
cat("bg range:", range(bg[, 1]), "..", range(bg[, 25]), "\n")
cat("bg col1 head:", head(bg[,1], 10), "\n")
