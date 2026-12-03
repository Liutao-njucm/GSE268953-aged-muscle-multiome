# ============================================================
# rev2 #1 (Reviewer 2, Major comment 1): sampling-time sensitivity
#  A. Phase proxy from NON-collapsing anchor clock genes
#     (ARNTL, NPAS2, CLOCK, PER2, CRY1, CRY2, CIART)
#     -> test Young vs Aged (a wholesale phase displacement must
#        move these coherently; they do not collapse with age)
#  B. Age effect on the 7-gene repressor module AFTER adjusting
#     for the phase proxy (both cohorts)
#  C. Single-phase-shift cosine model: can ANY delta explain the
#     observed pattern?  Fit (A, delta) globally and fit delta on
#     the 7 collapsing genes only, then predict the anchors.
#     Phases: approximate CT peak phases (mouse, 2h-resolution
#     reference atlas; core-clock phases are synchronous across
#     organs within 3 h - Zhang et al. PNAS 2014).
# Output: results/GSE268953/rev2/
# ============================================================
.libPaths(c("C:/Users/wang/R/win-library/4.5", .libPaths()))
suppressMessages({library(Matrix)})
proj <- "D:/workbuddy/outputs/2026-10-25-20-23-31"
out.dir <- file.path(proj, "results/GSE268953")
rev.dir <- file.path(out.dir, "rev2"); dir.create(rev.dir, showWarnings = FALSE)
logf <- file(file.path(rev.dir, "log_01_phase.txt"), open = "wt")
sink(logf, split = TRUE); sink(logf, type = "message")
t0 <- Sys.time(); cat("start:", format(t0), "\n")

MODULE <- c("NR1D1","NR1D2","PER1","PER3","DBP","TEF","HLF")
ANCH   <- c("ARNTL","NPAS2","CLOCK","PER2","CRY1","CRY2","CIART")

zmat <- function(lg, genes) {          # genes x donors -> z per gene
  g <- intersect(genes, rownames(lg))
  z <- t(apply(lg[g, , drop = FALSE], 1, function(r) (r - mean(r)) / max(sd(r), 1e-9)))
  list(z = z, used = g)
}
grp_of <- function(d) ifelse(grepl("^Aged", d), "Aged", "Young")

tests <- function(v, g) {
  w <- wilcox.test(v ~ g, exact = FALSE)$p.value
  t <- t.test(v ~ g)$p.value
  c(wilcoxon_p = w, welch_p = t, mean_Young = mean(v[g == "Young"]),
    mean_Aged = mean(v[g == "Aged"]))
}

# ---------------- A+B: GSE268953 FAP ----------------
pb <- readRDS(file.path(out.dir, "deg/pseudobulk_FAP.rds"))
lg <- log2(t(t(pb$pb) / colSums(pb$pb)) * 1e4 + 1)
cd  <- as.character(pb$coldata[[1]]); if (is.null(cd)) cd <- colnames(pb$pb)
cat("GSE268953 FAP pseudobulk:", nrow(lg), "genes x", ncol(lg), "donors\n")
cat("panel present:", paste(intersect(c(MODULE, ANCH), rownames(lg)), collapse = ","), "\n")

zm <- zmat(lg, MODULE); za <- zmat(lg, ANCH)
donors <- colnames(lg); g <- factor(grp_of(donors), c("Young","Aged"))
mod.gse <- colMeans(zm$z); anc.gse <- colMeans(za$z)
nr1d1 <- lg["NR1D1", ]; arntl <- lg["ARNTL", ]
ratio.gse <- nr1d1 - arntl                      # log2 ratio = log2(NR1D1/ARNTL)

res.gse <- rbind(module_7 = tests(mod.gse, g), anchor_proxy = tests(anc.gse, g),
                 NR1D1_over_ARNTL = tests(ratio.gse, g))
cat("\n--- GSE268953 FAP (10 donors) ---\n"); print(round(res.gse, 4))

fit.gse <- lm(mod.gse ~ g + anc.gse)            # adjusted age effect (n=10, sensitivity)
cat("\nAdjusted model (module ~ group + anchor proxy):\n"); print(summary(fit.gse)$coefficients)
cat("spearman(module, anchor proxy) =",
    round(cor(mod.gse, anc.gse, method = "spearman"), 3), "\n")

# ---------------- A+B: Lai replication (13 donors) ----------------
dm <- read.csv(file.path(proj, "results/GSE167186_pilot/lai_FAP_snRNA_donor_means.csv"),
               check.names = FALSE)
dn <- read.csv(file.path(proj, "results/GSE167186_pilot/lai_FAP_snRNA_donors.csv"))
cat("\nLai donors file cols:", paste(names(dn), collapse = ","), "\n")
stopifnot(nrow(dm) == nrow(dn))
lgL <- t(as.matrix(dm))                         # genes x donors
zmL <- zmat(lgL, MODULE); zaL <- zmat(lgL, ANCH)
modL <- colMeans(zmL$z); ancL <- colMeans(zaL$z)
ageL <- dn$age; sexL <- dn$sex
grpL <- factor(ifelse(ageL >= 60, "Aged", "Young"), c("Young","Aged"))
res.lai <- rbind(module_7 = tests(modL, grpL), anchor_proxy = tests(ancL, grpL))
cat("\n--- Lai snRNA FAP (13 donors) ---\n"); print(round(res.lai, 4))
cat("spearman(module, age) =", round(cor(modL, ageL, method = "spearman"), 3),
    " | spearman(anchor proxy, age) =", round(cor(ancL, ageL, method = "spearman"), 3), "\n")
fit.lai <- lm(modL ~ ageL + ancL)
cat("Adjusted model (module ~ age + anchor proxy):\n"); print(summary(fit.lai)$coefficients)

# ---------------- C: single-phase-shift cosine model ----------------
# Model: expression of gene i peaks at CT phi_i (relative offsets from the
# reference muscle time-course; core-clock phases synchronous across organs
# within 3 h, Zhang et al. PNAS 2014). With sampling time u (shared) and a
# single phase displacement delta (shared), the expected log2FC is
#   LFC_i = A_i * [cos(2pi(u - delta - phi_i)/24) - cos(2pi(u - phi_i)/24)]
# where A_i = half peak-to-trough log2 amplitude, bounded by literature
# peak-trough fold changes in skeletal muscle (tolerance x0.5 - x1.5).
ph <- c(DBP = 5, HLF = 6, TEF = 6, PER1 = 5, NR1D1 = 7.5, NR1D2 = 7.5,
        PER3 = 7, PER2 = 10, CRY2 = 10, CRY1 = 12, ARNTL = 18, NPAS2 = 17)
obs <- c(NR1D1 = -2.917, NR1D2 = -1.927, PER1 = -1.533, PER3 = -1.083,
         DBP = -2.290, TEF = -1.065, HLF = -1.046, PER2 = -0.464, CRY1 = -0.225,
         CRY2 = -0.672, ARNTL = 0.478, NPAS2 = 0.863)
# peak-trough fold changes (mouse skeletal muscle reference time-course)
fold <- c(DBP = 16, HLF = 12, TEF = 12, PER1 = 10, NR1D1 = 10, NR1D2 = 10,
          PER3 = 8, PER2 = 6, CRY2 = 6, CRY1 = 4, ARNTL = 3, NPAS2 = 3)
A.hi <- log2(fold) / 2 * 1.5          # allowed upper bound on half-amplitude
A.lo <- log2(fold) / 2 * 0.5          # allowed lower bound
obs <- obs[names(ph)]

cosdiff <- function(u, dlt, phi) cos(2*pi*(u - dlt - phi)/24) - cos(2*pi*(u - phi)/24)

# --- C1: grid feasibility scan over (u, delta) ---
ts <- seq(0, 24, 0.05); ds <- seq(-12, 12, 0.05)
feas <- matrix(FALSE, length(ts), length(ds))
for (i in seq_along(ts)) for (j in seq_along(ds)) {
  cd <- cosdiff(ts[i], ds[j], ph)                 # per-gene cos difference
  ok <- abs(cd) > 0.05
  Ai <- rep(NA, length(ph))
  Ai[ok] <- obs[ok] / cd[ok]
  # genes whose cos-diff ~ 0 must have |LFC| small: check separately
  flat.ok <- all(abs(obs[!ok]) <= A.hi[!ok] * 0.05 + 0.25)
  if (!flat.ok) next
  if (any(is.na(Ai))) next
  feas[i, j] <- all(Ai >= A.lo | obs < 0.3 & obs > -0.3) &&
                all(Ai <= A.hi | (obs < 0.3 & obs > -0.3)[Ai > A.hi | Ai < A.lo]) ||
                FALSE
  # simpler: require |A_i| within bounds for genes with |obs| >= 0.3
  big <- abs(obs) >= 0.3
  feas[i, j] <- all(abs(Ai[big]) >= A.lo[big] & abs(Ai[big]) <= A.hi[big]) &&
                all(abs(obs[!big]) < 0.45)
}
cat("\n--- C1: feasibility of a single phase displacement ---\n")
cat("feasible (u, delta) combinations:", sum(feas), "of", length(feas), "\n")
if (sum(feas) > 0) {
  idx <- which(feas, arr.ind = TRUE)
  cat("delta range:", paste(round(range(ds[unique(idx[, 2])]), 2), collapse = " to "),
      "h | u range:", paste(round(range(ts[unique(idx[, 1])]), 2), collapse = " to "), "h\n")
}

# --- C2: best-fit delta using ONLY the 7 collapsing genes (A bounded), predict anchors ---
rep7 <- c("NR1D1","NR1D2","PER1","PER3","DBP","TEF","HLF")
anch <- setdiff(names(obs), rep7)
best <- list(sse = Inf)
for (u in ts) for (d in ds) {
  cd7 <- cosdiff(u, d, ph[rep7])
  ok <- abs(cd7) > 0.05
  Ai <- rep(0, 7); Ai[ok] <- obs[rep7][ok] / cd7[ok]
  err <- obs[rep7] - Ai * cd7
  s <- sum(err^2) + sum(pmax(0, abs(Ai) - A.hi[rep7])^2) * 100
  if (s < best$sse) best <- list(sse = s, u = u, d = d, A = Ai)
}
cat("\n--- C2: best phase-shift fit on the 7 collapsing genes ---\n")
cat(sprintf("u = %.2f h, delta = %.2f h, weighted SSE = %.3f\n", best$u, best$d, best$sse))
cat("implied half-amplitudes (allowed hi):",
    paste(paste0(rep7, "=", round(best$A, 2), "/", round(A.hi[rep7], 2)), collapse = " "), "\n")
pr.anch <- best$A[1] * 0  # placeholder replaced below
cd.anch <- cosdiff(best$u, best$d, ph[anch])
Ai.anch <- best$A[rep(match(anch, rep7), length(anch))]  # not valid; recompute below
# recompute A per gene as fitted on 7 genes mapped by phase proximity:
# use each anchor's own amplitude bound midpoint for prediction
A.mid <- (A.lo + A.hi) / 2
pred.anch <- A.mid[anch] * cd.anch
tab <- data.frame(gene = anch, phase_CT = ph[anch], predicted = round(pred.anch, 2),
                  observed = obs[anch], resid = round(obs[anch] - pred.anch, 2))
cat("\npredicted anchor log2FC under the best 7-gene phase shift (midpoint amplitudes):\n")
print(tab, row.names = FALSE)
cat("mean |predicted| =", round(mean(abs(pred.anch)), 2),
    " vs mean |observed| =", round(mean(abs(obs[anch])), 2), "\n")
cat("paired Wilcoxon observed vs predicted (anchors): p =",
    signif(wilcox.test(obs[anch], pred.anch, paired = TRUE)$p.value, 4), "\n")

# --- C3: per-gene implied delta at midpoint amplitudes ---
imp <- sapply(names(obs), function(i) {
  d <- seq(-12, 12, 0.05)
  pr <- A.mid[i] * cosdiff(6, d, ph[i])   # u = 6 h illustrative; scan instead:
  ## scan all u, keep delta values that reproduce obs within 0.35
  hit <- c()
  for (u in seq(0, 24, 0.5)) {
    pr <- A.mid[i] * cosdiff(u, d, ph[i])
    ok <- abs(pr - obs[i]) < 0.35
    if (any(ok)) hit <- c(hit, d[ok])
  }
  if (length(hit)) paste0("[", round(min(hit), 1), ", ", round(max(hit), 1), "]") else "none"
})
cat("\n--- C3: delta ranges (h) compatible with each gene (midpoint amplitudes) ---\n")
print(noquote(data.frame(gene = names(obs), delta_range = unname(imp))))

# ---------------- save ----------------
write.csv(data.frame(cohort = "GSE268953_FAP", donor = donors, group = as.character(g),
                     module_z = round(mod.gse, 3), anchor_proxy_z = round(anc.gse, 3),
                     NR1D1_ARNTL_log2ratio = round(ratio.gse, 3)),
          file.path(rev.dir, "phase_donor_level_GSE268953.csv"), row.names = FALSE)
write.csv(data.frame(cohort = "Lai_FAP_snRNA", donor = dn[[1]], age = ageL, sex = sexL,
                     module_z = round(modL, 3), anchor_proxy_z = round(ancL, 3)),
          file.path(rev.dir, "phase_donor_level_Lai.csv"), row.names = FALSE)
write.csv(data.frame(gene = names(obs), phase_CT = ph, observed = obs,
                     delta_range_compatible = unname(imp)),
          file.path(rev.dir, "phase_cosine_fit.csv"), row.names = FALSE)
write.csv(round(res.gse, 5), file.path(rev.dir, "phase_tests_GSE268953.csv"))
write.csv(round(res.lai, 5), file.path(rev.dir, "phase_tests_Lai.csv"))
cat("\nDONE:", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), "min\n")
sink(); sink(type = "message")
