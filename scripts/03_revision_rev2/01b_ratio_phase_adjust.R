# ============================================================
# rev2 #1b: phase adjustment using the reviewer-named proxy
#   NR1D1/ARNTL ratio (log2) as per-donor internal phase estimate.
#   Reviewer's prescription: "estimate per-donor circadian phase
#   (e.g., NR1D1/ARNTL ratio) and show the age effect survives
#   adjustment for it."
#   - GSE268953 FAP pseudobulk (10 donors): module ~ group + ratio
#   - Lai snRNA FAP (13 donors):            module ~ age  + ratio
# Output: rev2/phase_ratio_adjustment.csv + console log
# ============================================================
.libPaths(c("C:/Users/wang/R/win-library/4.5", .libPaths()))
suppressMessages({library(Matrix)})
proj <- "D:/workbuddy/outputs/2026-10-25-20-23-31"
out.dir <- file.path(proj, "results/GSE268953")
rev.dir <- file.path(out.dir, "rev2")
logf <- file(file.path(rev.dir, "log_01b_ratio.txt"), open = "wt")
sink(logf, split = TRUE); sink(logf, type = "message")
t0 <- Sys.time(); cat("start:", format(t0), "\n")

MODULE <- c("NR1D1","NR1D2","PER1","PER3","DBP","TEF","HLF")
ANCH   <- c("ARNTL","NPAS2","CLOCK","PER2","CRY1","CRY2","CIART")
grp_of <- function(d) ifelse(grepl("^Aged", d), "Aged", "Young")

zmat <- function(lg, genes) {
  g <- intersect(genes, rownames(lg))
  z <- t(apply(lg[g, , drop = FALSE], 1, function(r) (r - mean(r)) / max(sd(r), 1e-9)))
  list(z = z, used = g)
}
tests <- function(v, g) c(wilcoxon_p = wilcox.test(v ~ g, exact = FALSE)$p.value,
                          welch_p = t.test(v ~ g)$p.value,
                          mean_Young = mean(v[g == "Young"]), mean_Aged = mean(v[g == "Aged"]))

rows <- list()

# ---------------- GSE268953 FAP ----------------
pb <- readRDS(file.path(out.dir, "deg/pseudobulk_FAP.rds"))
lg <- log2(t(t(pb$pb) / colSums(pb$pb)) * 1e4 + 1)
donors <- colnames(lg); g <- factor(grp_of(donors), c("Young","Aged"))
stopifnot(all(c("NR1D1","ARNTL") %in% rownames(lg)))
ratio.g <- lg["NR1D1", ] - lg["ARNTL", ]          # log2(NR1D1/ARNTL)
zm <- zmat(lg, MODULE); mod.g <- colMeans(zm$z)
za <- zmat(lg, ANCH);   anc.g <- colMeans(za$z)

cat("=== GSE268953 FAP (10 donors) ===\n")
cat("NR1D1/ARNTL log2 ratio, Young vs Aged:\n")
print(round(tests(ratio.g, g), 4))
fit <- lm(mod.g ~ g + ratio.g)
co <- summary(fit)$coefficients
cat("\nmodule ~ group + NR1D1/ARNTL ratio:\n"); print(co)
cat("spearman(module, ratio) =", round(cor(mod.g, ratio.g, method = "spearman"), 3), "\n")
cat("spearman(ratio, anchor proxy) =", round(cor(ratio.g, anc.g, method = "spearman"), 3), "\n")
rows$GSE268953 <- data.frame(cohort = "GSE268953_FAP",
  ratio_group_p = tests(ratio.g, g)["welch_p"],
  module_age_p_unadj = summary(lm(mod.g ~ g))$coefficients[2, 4],
  module_age_p_adj_ratio = co["gAged", "Pr(>|t|)"],
  coef_group_adj = co["gAged", "Estimate"],
  coef_ratio = co["ratio.g", "Estimate"])

# ---------------- Lai snRNA FAP ----------------
dm <- read.csv(file.path(proj, "results/GSE167186_pilot/lai_FAP_snRNA_donor_means.csv"),
               check.names = FALSE)
dn <- read.csv(file.path(proj, "results/GSE167186_pilot/lai_FAP_snRNA_donors.csv"))
lgL <- t(as.matrix(dm)); colnames(lgL) <- dn[[1]]
cat("\n=== Lai snRNA FAP (13 donors) ===\n")
cat("NR1D1 present:", "NR1D1" %in% rownames(lgL), "| ARNTL present:", "ARNTL" %in% rownames(lgL), "\n")
if (all(c("NR1D1","ARNTL") %in% rownames(lgL))) {
  ratioL <- lgL["NR1D1", ] - lgL["ARNTL", ]
  ageL <- dn$age; grpL <- factor(ifelse(ageL >= 60, "Aged", "Young"), c("Young","Aged"))
  zmL <- zmat(lgL, MODULE); modL <- colMeans(zmL$z)
  zaL <- zmat(lgL, ANCH);   ancL <- colMeans(zaL$z)
  cat("NR1D1/ARNTL log2 ratio vs age (spearman):", round(cor(ratioL, ageL, method = "spearman"), 3), "\n")
  cat("ratio, Young vs Aged:\n"); print(round(tests(ratioL, grpL), 4))
  fitL <- lm(modL ~ ageL + ratioL)
  coL <- summary(fitL)$coefficients
  cat("\nmodule ~ age + NR1D1/ARNTL ratio:\n"); print(coL)
  cat("spearman(module, ratio) =", round(cor(modL, ratioL, method = "spearman"), 3), "\n")
  rows$Lai <- data.frame(cohort = "Lai_FAP_snRNA",
    ratio_group_p = tests(ratioL, grpL)["welch_p"],
    module_age_p_unadj = summary(lm(modL ~ ageL))$coefficients[2, 4],
    module_age_p_adj_ratio = coL["ageL", "Pr(>|t|)"],
    coef_group_adj = coL["ageL", "Estimate"],
    coef_ratio = coL["ratioL", "Estimate"])
} else {
  cat("ratio not computable in Lai panel -> anchor-proxy adjustment remains the Lai evidence\n")
}

res <- do.call(rbind, rows)
cat("\n==== summary ====\n"); print(res)
write.csv(res, file.path(rev.dir, "phase_ratio_adjustment.csv"), row.names = TRUE)
cat("\nDONE:", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), "min\n")
sink(); sink(type = "message")
