# ============================================================
# rev2 #2 (Reviewer 2, Major comment 2) - v2, honest denominators
#   Decomposition of the 90.3% "chromatin-primed" figure:
#     238 genes with age-open enhancers =
#       106 NOT MEASURED in RNA (dropped by >=10 counts in >=5 donors)
#     + 109 measured but non-significant
#     +  23 concordant (Coupled_up)   -> 23/132 = 17.4% of measured
#   Power-aware null: complete coupling (true RNA LFC = chromatin
#   effect size, continuous); simulate donor NB counts from the
#   FULL-gene DESeq2 fit (all 36,601 genes), apply the identical
#   measurability filter and 5v5 Wald test (padj<0.05 & |LFC|>1,
#   BH over the measured-gene burden), and compare.
# Output: results/GSE268953/rev2/
# ============================================================
.libPaths(c("C:/Users/wang/R/win-library/4.5", .libPaths()))
suppressMessages({library(DESeq2); library(Matrix); library(Seurat)})
proj <- "D:/workbuddy/outputs/2026-10-25-20-23-31"
out.dir <- file.path(proj, "results/GSE268953")
rev.dir <- file.path(out.dir, "rev2"); dir.create(rev.dir, showWarnings = FALSE)
logf <- file(file.path(rev.dir, "log_02_power.txt"), open = "wt")
sink(logf, split = TRUE); sink(logf, type = "message")
t0 <- Sys.time(); cat("start:", format(t0), "\n"); set.seed(20261202)

meta <- read.csv(file.path(out.dir, "cell_metadata.csv"), stringsAsFactors = FALSE)
qcl  <- readRDS(file.path(out.dir, "samples_qc_list.rds"))
donors <- c(paste0("Young_", 1:5), paste0("Aged_", 1:5))
grp <- factor(ifelse(grepl("^Aged", donors), "Aged", "Young"), c("Young", "Aged"))
coldata2 <- data.frame(row.names = donors, group = grp)

# ---- rebuild ALL-gene FAP pseudo-bulk per donor ----
cat("rebuilding full-gene FAP pseudobulk from per-sample objects...\n")
pb.list <- list()
for (s in donors) {
  o <- qcl[[s]]
  sel <- meta$barcode[meta$sample == s & meta$celltype == "FAP"]
  keep <- intersect(gsub(paste0("^", s, "_"), "", sel), colnames(o))
  m <- GetAssayData(o[["RNA"]], layer = "counts")[, keep]
  pb.list[[s]] <- setNames(Matrix::rowSums(m), rownames(m))
  cat(" ", s, "FAP cells:", length(keep), "\n"); rm(o, m); invisible(gc())
}
rn <- Reduce(intersect, lapply(pb.list, names))
pb <- sapply(pb.list, function(v) v[rn])
pb <- pb[rowSums(pb) > 0, , drop = FALSE]
cat("full pseudobulk:", dim(pb)[1], "genes x", dim(pb)[2], "donors\n")

# ---- the original measurability filter (>=10 counts in >=5 donors) ----
meas <- rowSums(pb >= 10) >= 5
cat("genes passing measurability filter:", sum(meas), "of", nrow(pb), "\n")

# ---- DESeq2 fit on all genes ----
dds <- DESeqDataSetFromMatrix(pb, coldata2, ~ group)
dds <- DESeq(dds, quiet = TRUE)
sf <- sizeFactors(dds)
baseMean <- mcols(dds)$baseMean
disp <- mcols(dds)$dispersion
disp[is.na(disp)] <- max(disp, na.rm = TRUE)
cat("DESeq2 fit done. size factors:", paste(round(sf, 3), collapse = ", "), "\n")

# ---- target set ----
cp <- read.csv(file.path(out.dir, "coupling_gene_level_by_celltype.csv"), stringsAsFactors = FALSE)
fap <- cp[cp$celltype == "FAP", ]
tg <- fap[fap$chrom_sig == "TRUE" & fap$chrom_score > 0, ]
n.target <- nrow(tg)
obs.up <- sum(tg$class == "Coupled_up")
ix <- match(tg$gene, rownames(pb))
unmeas <- is.na(ix) | !meas[ix]
meas.t <- !unmeas
cat("\nDecomposition of the", n.target, "target genes (real data, padj<0.05 threshold):\n")
cat("  measurable:", sum(meas.t), "| NOT measurable:", sum(unmeas),
    "(zero counts in FAP nuclei -> untestable)\n")
cat("  observed Coupled_up:", obs.up, "->", round(obs.up / sum(meas.t), 3), "of measured,",
    round(obs.up / n.target, 3), "of all\n")
cat("  target |LFC| median:", round(median(tg$chrom_score), 2), "\n")

# ---- power simulation under complete coupling (measured genes only) ----
tg.m <- tg[meas.t, ]
lfc.true <- tg.m$chrom_score; names(lfc.true) <- tg.m$gene
bm.t <- baseMean[ix[meas.t]]; disp.t <- disp[ix[meas.t]]
stopifnot(!any(is.na(bm.t)), !any(is.na(disp.t)))

# ---- power simulation under complete coupling (measured genes only) ----
B <- 500
n.burden <- sum(meas)          # BH burden = number of genes entering testing
det.frac.meas <- numeric(B)    # detected among measured (132)
det.frac.all  <- numeric(B)    # detected among all 238 (measurable only can fire)
det.padj.meas <- numeric(B)    # padj<0.05 only, among measured
for (b in 1:B) {
  sim <- matrix(0L, nrow(tg.m), 10, dimnames = list(tg.m$gene, donors))
  for (j in seq_len(10)) {
    isA <- grp[j] == "Aged"
    mu <- sf[j] * bm.t * ifelse(isA, 2^(lfc.true / 2), 2^(-lfc.true / 2))
    sim[, j] <- rnbinom(nrow(tg.m), mu = mu, size = 1 / disp.t)
  }
  dds.s <- DESeqDataSetFromMatrix(sim, coldata2, ~ group)
  sizeFactors(dds.s) <- sf
  dispersions(dds.s) <- disp.t
  dds.s <- nbinomWaldTest(dds.s, quiet = TRUE)
  r.s <- results(dds.s, independentFiltering = FALSE)
  p <- r.s$pvalue; lfch <- r.s$log2FoldChange
  ok <- !is.na(p)
  rk <- rank(p[ok], ties.method = "first")
  padj <- pmin(1, p[ok] * n.burden / rk)
  det <- padj < 0.05 & lfch > 1
  det.padj.meas[b] <- mean(padj < 0.05)
  det.frac.meas[b] <- mean(det)                     # of measured 132
  d2 <- setNames(rep(FALSE, nrow(tg)), tg$gene)
  d2[rownames(sim)[ok][det]] <- TRUE
  det.frac.all[b] <- mean(d2)                       # of all 238
  if (b %% 100 == 0) cat("iter", b, "| det(meas)", round(mean(det.frac.meas[1:b]), 3), "\n")
}

cat("\n==== RESULTS ====\n")
cat("BH burden (measured genes):", n.burden, "\n")
cat("Null detected fraction AMONG MEASURED (", sum(meas.t), "): median =", round(median(det.frac.meas), 3),
    " mean =", round(mean(det.frac.meas), 3),
    " 2.5-97.5% =", paste(round(quantile(det.frac.meas, c(.025, .975)), 3), collapse = "-"), "\n")
cat("  observed (real data):", obs.up, "/", sum(meas.t), "=", round(obs.up / sum(meas.t), 3), "\n")
cat("  empirical P(null <= observed):", signif(mean(det.frac.meas <= obs.up / sum(meas.t)), 4), "\n")
cat("Null detected fraction OF ALL", n.target, ": median =", round(median(det.frac.all), 3),
    " | observed:", obs.up, "/", n.target, "=", round(obs.up / n.target, 3), "\n")
cat("Null 'primed-looking' (1 - det.frac.all): median =", round(1 - median(det.frac.all), 3),
    " | observed", round(100 * (1 - obs.up / n.target), 1), "%\n", sep = "")
cat("Null detection among measured at padj<0.05 alone: median =",
    round(median(det.padj.meas), 3), "\n")

write.csv(data.frame(iteration = 1:B,
                     detected_fraction_of_measured = det.frac.meas,
                     detected_fraction_of_all = det.frac.all,
                     detected_padj_only_of_measured = det.padj.meas),
          file.path(rev.dir, "power_sim_iterations.csv"), row.names = FALSE)
write.csv(data.frame(gene = tg$gene, chrom_score = round(tg$chrom_score, 3),
                     measurable = meas.t,
                     baseMean = ifelse(is.na(ix), 0, round(baseMean[ix], 1)),
                     dispersion = ifelse(is.na(ix), NA, round(disp[ix], 3))),
          file.path(rev.dir, sprintf("power_target_genes_%d.csv", n.target)), row.names = FALSE)
cat("\nDONE:", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), "min\n")
sink(); sink(type = "message")
