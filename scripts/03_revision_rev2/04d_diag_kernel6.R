.libPaths(c("C:/Users/wang/R/win-library/4.5", .libPaths()))
suppressMessages({ library(Rcpp) })
sourceCpp("D:/workbuddy/outputs/2026-10-25-20-23-31/scripts_rev2/chromvar_kernel.cpp")
# tiny: nP=6, NBG=1, bg mapping: i -> bg[i,1]
bgm <- matrix(c(3, 5, 6, 1, 3, 2), ncol = 1)  # i=1->3, 2->5, 3->6, 4->1, 5->3, 6->2
for (j in 1:6) {
  inv.cpp <- bg_inv_debug(as.vector(bgm), 6L, 1L, j - 1L, 0L)
  inv.r   <- which(bgm[, 1] == j)
  cat("j =", j, "| kernel:", paste(sort(inv.cpp), collapse = ","),
      "| R:", paste(sort(inv.r), collapse = ","), "\n")
}
