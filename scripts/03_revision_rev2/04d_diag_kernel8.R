.libPaths(c("C:/Users/wang/R/win-library/4.5", .libPaths()))
suppressMessages({ library(Rcpp) })
sourceCpp("D:/workbuddy/outputs/2026-10-25-20-23-31/scripts_rev2/chromvar_kernel.cpp")
bgm <- matrix(c(3,5,6,1,3,2, 2,2,4,4,6,1, 5,1,3,6,2,4), ncol = 3)
storage.mode(bgm) <- "integer"
d <- bg_dump(as.vector(bgm), 6L, 3L)
ptr <- d$ptr   # (nP+1) x NBG
cat("ptr col1 (b0=0):", ptr[, 1], "\n")
cat("ptr col2 (b0=1):", ptr[, 2], "\n")
cat("ptr col3 (b0=2):", ptr[, 3], "\n")
cat("list[1:7]  (b0=0):", d$list[1:7], "\n")
cat("list[8:14] (b0=1):", d$list[8:14], "\n")
cat("list[15:21](b0=2):", d$list[15:21], "\n")
# R-side faithful simulation
nP <- 6L; NBG <- 3L
Bgv <- as.vector(bgm)
ptr2 <- matrix(0L, nP + 1, NBG)
for (b in 1:NBG) {
  for (i in 1:nP) { j <- Bgv[i + (b-1)*nP]; ptr2[j + 1, b] <- ptr2[j + 1, b] + 1L }
  for (j in 1:nP) ptr2[j + 1, b] <- ptr2[j + 1, b] + ptr2[j, b]
}
cat("R-sim ptr col1:", ptr2[, 1], "\n")
cat("R-sim ptr col2:", ptr2[, 2], "\n")
cat("R-sim ptr col3:", ptr2[, 3], "\n")
lst2 <- integer(NBG * (nP + 1))
for (b in 1:NBG) {
  fill <- ptr2[, b]
  for (i in 1:nP) {
    j <- Bgv[i + (b-1)*nP]
    lst2[fill[j] + 1 + (b-1)*(nP+1)] <- i - 1L
    fill[j] <- fill[j] + 1L
  }
}
cat("R-sim list b0=0:", lst2[1:7] + 1L, "\n")
cat("R-sim list b0=1:", lst2[8:14] + 1L, "\n")
cat("R-sim list b0=2:", lst2[15:21] + 1L, "\n")
