# ============================================================
# rev2 #5 (Reviewer 2, Major comment 5):
#   Motif redundancy -> merge redundant motifs into families
#   before interpreting the "clock motif enrichment" (Fig. 4c).
#   - quantify pairwise PWM similarity among clock / CEBP motifs
#   - data-driven clustering of ALL enriched motifs (corr >= 0.6)
#   - re-run the identical binomial enrichment on family-merged
#     motif sets (union of member motif-positive peaks)
# Output: results/GSE268953/rev2/
# ============================================================
.libPaths(c("C:/Users/wang/R/win-library/4.5", .libPaths()))
suppressMessages({
  library(Matrix); library(GenomicRanges); library(motifmatchr)
  library(JASPAR2024); library(TFBSTools); library(DBI); library(RSQLite)
})
proj <- "D:/workbuddy/outputs/2026-10-25-20-23-31"
out.dir <- file.path(proj, "results/GSE268953")
rev.dir <- file.path(out.dir, "rev2"); dir.create(rev.dir, showWarnings = FALSE)
logf <- file(file.path(rev.dir, "log_05_motif_family.txt"), open = "wt")
sink(logf, split = TRUE); sink(logf, type = "message")
t0 <- Sys.time(); cat("start:", format(t0), "\n")

# ---- 1. load data ----
MI <- readRDS(file.path(out.dir, "consensus_motif_matches.rds"))  # peaks x motifs
da <- read.csv(file.path(out.dir, "DA_peaks_Aged_vs_Young_by_celltype.csv"),
               stringsAsFactors = FALSE)
da <- da[!is.na(da$padj), ]
id2tf <- read.csv(file.path(out.dir, "motif_id_to_tf_name.csv"), stringsAsFactors = FALSE)
tested <- unique(da$peak)
mi.t <- MI[as.integer(tested), , drop = FALSE]
motif.names <- colnames(mi.t)
motif.size <- Matrix::colSums(mi.t)
cat("tested peaks:", length(tested), "| motifs:", length(motif.names), "\n")

# ---- 2. PWM similarity among clock-relevant motifs ----
db <- JASPAR2024::JASPAR2024(); con <- DBI::dbConnect(RSQLite::SQLite(), db@db)
pfm <- getMatrixSet(con, opts = list(species = 9606, collection = "CORE",
                                     all_versions = FALSE))
DBI::dbDisconnect(con)

clock.tfs <- c("NR1D1","NR1D2","RORA","RORB","RORC","DBP","HLF","TEF","NFIL3",
               "CEBPA","CEBPB","CEBPD","CEBPG","ARNTL","CLOCK","NPAS2",
               "BHLHE40","BHLHE41","E4BP4","MLX","MAX","USF1","USF2","TCF3","TCF4","TCF12")
tf.of <- setNames(id2tf$tf_name, id2tf$motif_id)
sel <- motif.names[motif.names %in% names(tf.of) & tf.of[motif.names] %in% clock.tfs]
sel <- sel[motif.size[sel] >= 10]
cat("clock-relevant motifs retained:", paste(sel, "(", tf.of[sel], ")", collapse = ", "), "\n")

# PWM -> matrix (PFM + pseudo), normalise columns
pwm_of <- function(id) {
  m <- Matrix::as.matrix(TFBSTools::Matrix(pfm[[id]]))
  m <- m + 0.001
  sweep(m, 2, colSums(m), "/")
}
pwm.list <- lapply(sel, pwm_of); names(pwm.list) <- sel

# pairwise similarity: max over offsets of mean correlation of 4 rows
sim_mat <- function(p1, p2) {
  w2 <- ncol(p2); best <- -1
  # try sliding p1 over p2 (pad p1)
  for (off in -(w2 - 1):(w2 - 1)) {
    cols <- 1:w2
    j <- cols + off
    ok <- j >= 1 & j <= ncol(p1)
    if (sum(ok) < 4) next
    a <- p1[, j[ok], drop = FALSE]; b <- p2[, cols[ok], drop = FALSE]
    r <- mean(sapply(1:4, function(i) suppressWarnings(cor(a[i, ], b[i, ]))))
    if (is.finite(r) && r > best) best <- r
  }
  best
}
S <- matrix(NA, length(sel), length(sel), dimnames = list(sel, sel))
for (i in seq_along(sel)) for (j in seq_along(sel)) {
  if (i == j) { S[i, j] <- 1; next }
  if (i < j) { S[i, j] <- S[j, i] <- sim_mat(pwm.list[[i]], pwm.list[[j]]) }
}
cat("\nPWM similarity matrix (clock-relevant motifs):\n")
print(round(S, 2))
write.csv(round(S, 3), file.path(rev.dir, "pwm_similarity_clock_motifs.csv"))

# ---- 3. data-driven clustering of ALL enriched motifs (FAP up) ----
fap.up <- da$peak[da$celltype == "FAP" & da$padj < 0.05 & da$log2FoldChange > 0.58]
fg.idx <- match(intersect(fap.up, tested), tested)
fg.hits <- Matrix::colSums(mi.t[fg.idx, , drop = FALSE])
bg.hits <- Matrix::colSums(mi.t[-fg.idx, , drop = FALSE])
n.fg <- length(fg.idx); n.bg <- nrow(mi.t) - n.fg
or <- (fg.hits / pmax(n.fg - fg.hits, 1)) / (bg.hits / pmax(n.bg - bg.hits, 1))
p <- pbinom(fg.hits - 1, n.fg, (fg.hits + bg.hits) / (n.fg + n.bg), lower.tail = FALSE)
enr <- data.frame(motif = motif.names, tf = tf.of[motif.names],
                  odds_ratio = as.vector(or), p = as.vector(p),
                  fdr = p.adjust(as.vector(p), "BH"), stringsAsFactors = FALSE)
enr <- enr[order(-enr$odds_ratio), ]
enr.sig <- enr[enr$fdr < 0.05 & enr$odds_ratio > 1 & motif.size[enr$motif] >= 10, ]
cat("\nFAP-up enriched motifs (FDR<0.05):", nrow(enr.sig), "\n")

sig.ids <- enr.sig$motif
sig.pwm <- lapply(sig.ids, pwm_of); names(sig.pwm) <- sig.ids
ns <- length(sig.ids)
Ssig <- matrix(1, ns, ns, dimnames = list(sig.ids, sig.ids))
for (i in 1:(ns - 1)) for (j in (i + 1):ns)
  Ssig[i, j] <- Ssig[j, i] <- sim_mat(sig.pwm[[i]], sig.pwm[[j]])
D <- as.dist(1 - Ssig)
hc <- hclust(D, method = "complete")
THRESH <- 0.6
cl <- cutree(hc, h = 1 - THRESH)
enr.sig$cluster <- cl
cat("clusters (corr >=", THRESH, "):", max(cl), "\n")
write.csv(enr.sig, file.path(rev.dir, "fap_up_enriched_motifs_clustered.csv"), row.names = FALSE)

# ---- 4. pre-specified merged families ----
families <- list(
  PAR_bZIP = sel[tf.of[sel] %in% c("DBP","HLF","TEF","NFIL3")],
  CEBP     = sel[tf.of[sel] %in% c("CEBPA","CEBPB","CEBPD","CEBPG")],
  RORE     = sel[tf.of[sel] %in% c("NR1D1","NR1D2")],
  ROR      = sel[tf.of[sel] %in% c("RORA","RORB","RORC")],
  CLOCK_BMAL_Ebox = sel[tf.of[sel] %in% c("ARNTL","CLOCK","NPAS2","BHLHE40","BHLHE41")],
  Ebox_bHLH_other = sel[tf.of[sel] %in% c("MLX","MAX","USF1","USF2","TCF3","TCF4","TCF12")]
)
# merge PAR_bZIP + CEBP into one combined family (they share the D-box/CEBP element)
families$PAR_bZIP_CEBP_merged <- c(families$PAR_bZIP, families$CEBP)
families$RORE_ROR_merged <- c(families$RORE, families$ROR)

# ---- 5. identical binomial enrichment on family-merged incidence ----
fisher_family <- function(fg, fam.ids) {
  fam.ix <- match(fam.ids, motif.names)
  fam.ix <- fam.ix[!is.na(fam.ix)]
  if (length(fam.ix) == 0) return(NULL)
  inc <- as.vector(Matrix::rowSums(mi.t[, fam.ix, drop = FALSE]) > 0)  # union
  fg.b <- tested %in% intersect(fg, tested)
  hits.fg <- sum(inc & fg.b); hits.bg <- sum(inc & !fg.b)
  n.fg <- sum(fg.b); n.bg <- sum(!fg.b)
  or <- (hits.fg / pmax(n.fg - hits.fg, 1)) / (hits.bg / pmax(n.bg - hits.bg, 1))
  p <- pbinom(hits.fg - 1, n.fg, (hits.fg + hits.bg) / (n.fg + n.bg), lower.tail = FALSE)
  data.frame(family = paste(fam.ids, collapse = ";"),
             n_family_peaks = sum(inc), hits_fg = hits.fg, fg_size = n.fg,
             expected = (hits.fg + hits.bg) / (n.fg + n.bg) * n.fg,
             odds_ratio = or, p = p, stringsAsFactors = FALSE)
}

for (dir in c("up", "down")) {
  fg <- da$peak[da$celltype == "FAP" & da$padj < 0.05 &
                da$log2FoldChange * ifelse(dir == "up", 1, -1) > 0.58]
  res <- do.call(rbind, lapply(names(families), function(f)
    fisher_family(fg, families[[f]]) |> transform(direction = dir)))
  if (dir == "up") res.up <- res else res.dn <- res
}
fam.res <- rbind(res.up, res.dn)
fam.res$fdr <- p.adjust(fam.res$p, "BH")
write.csv(fam.res, file.path(rev.dir, "fap_family_enrichment.csv"), row.names = FALSE)
cat("\n==== Family-level enrichment (FAP) ====\n")
print(fam.res[, c("direction","family","n_family_peaks","hits_fg","fg_size",
                  "expected","odds_ratio","p","fdr")], row.names = FALSE, digits = 3)

# ---- 6. pairwise peak overlap: PAR-bZIP vs CEBP ----
ix.dbp <- match(families$PAR_bZIP, motif.names); ix.dbp <- ix.dbp[!is.na(ix.dbp)]
ix.cep <- match(families$CEBP, motif.names); ix.cep <- ix.cep[!is.na(ix.cep)]
inc.dbp <- as.vector(rowSums(mi.t[, ix.dbp, drop = FALSE]) > 0)
inc.cep <- as.vector(rowSums(mi.t[, ix.cep, drop = FALSE]) > 0)
ov <- sum(inc.dbp & inc.cep); jac <- ov / sum(inc.dbp | inc.cep)
cat(sprintf("\nPAR-bZIP vs CEBP peak overlap: %d shared / union %d, Jaccard = %.3f\n",
            ov, sum(inc.dbp | inc.cep), jac))
writeLines(sprintf("PAR_bZIP peaks: %d | CEBP peaks: %d | shared: %d | Jaccard: %.3f",
                   sum(inc.dbp), sum(inc.cep), ov, jac),
           file.path(rev.dir, "parbzip_cebp_overlap.txt"))

cat("\nDONE:", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), "min\n")
sink(); sink(type = "message")
