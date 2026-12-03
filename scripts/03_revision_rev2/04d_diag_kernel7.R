.libPaths(c("C:/Users/wang/R/win-library/4.5", .libPaths()))
suppressMessages({ library(Rcpp) })
sourceCpp("D:/workbuddy/outputs/2026-10-25-20-23-31/scripts_rev2/chromvar_kernel.cpp")
# tiny: nP=6, NBG=3
bgm <- matrix(c(3,5,6,1,3,2,   # col1
                2,2,4,4,6,1,   # col2
                5,1,3,6,2,4), ncol = 3)  # col3
storage.mode(bgm) <- "integer"
allok <- TRUE
for (b in 1:3) for (j in 1:6) {
  inv.cpp <- bg_inv_debug(as.vector(bgm), 6L, 3L, j - 1L, b - 1L)
  inv.r   <- which(bgm[, b] == j)
  ok <- identical(sort(inv.cpp), sort(inv.r))
  if (!ok) { allok <- FALSE; cat("MISMATCH b=", b, " j=", j,
    "| kernel:", paste(sort(inv.cpp), collapse=","),
    "| R:", paste(sort(inv.r), collapse=","), "\n") }
}
cat(if (allok) "ALL OK\n" else "FAILURES\n")
