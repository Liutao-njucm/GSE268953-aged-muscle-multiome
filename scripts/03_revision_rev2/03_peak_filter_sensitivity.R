# ============================================================
# rev2 #3 (Reviewer 2, Major comment 3):
#   Peak-filter sensitivity. Original DA tested only the 45,713
#   regions called in ALL 10 samples (support=10); age-gained or
#   FAP-specific enhancers often escape this filter (not age-
#   neutral). Without fragment files, de novo peak calling is not
#   possible from GEO processed data -> sensitivity over support
#   thresholds instead:
#     tiers: support >= 10 (baseline) / >= 8 / >= 6 / >= 4
#   Per tier (FAP, donor pseudo-bulk 5v5 DESeq2):
#     a) DA peak counts (padj<0.05; and |LFC|>1), direction split
#     b) coupling: genes linked to age-open DA peaks -> fraction
#        with concordant RNA output vs primed (RNA fit on the same
#        full-gene FAP pseudo-bulk, padj<0.05 & |LFC|>1)
#     c) motif-family enrichment (PAR-bZIP/CEBP merged, RORE+ROR,
#        CLOCK E-box, AP-1) on age-open fg vs tested bg
# Output: results/GSE268953/rev2/
# ============================================================
.libPaths(c("C:/Users/wang/R/win-library/4.5", .libPaths()))
suppressMessages({
  library(Matrix); library(DESeq2); library(Seurat)
})
proj <- "D:/workbuddy/outputs/2026-10-25-20-23-31"
out.dir <- file.path(proj, "results/GSE268953")
rev.dir <- file.path(out.dir, "rev2")
logf <- file(file.path(rev.dir, "log_03_peakfilter.txt"), open = "wt")
sink(logf, split = TRUE); sink(logf, type = "message")
t0 <- Sys.time(); cat("start:", format(t0), "\n")

samples <- c(paste0("Young_", 1:5), paste0("Aged_", 1:5))
grp <- factor(ifelse(grepl("^Aged", samples), "Aged", "Young"), c("Young", "Aged"))

# ---- FAP ATAC pseudo-bulk per donor over union peaks ----
M <- NULL
for (s in samples) {
  o <- readRDS(file.path(out.dir, "atac_tmp", paste0("pb_", s, ".rds")))
  v <- as.numeric(o$pb[, "FAP"])
  M <- if (is.null(M)) matrix(v, ncol = 1) else cbind(M, v)
  rm(o); invisible(gc())
}
cons <- readRDS(file.path(out.dir, "consensus_peaks.rds"))
support <- readRDS(file.path(out.dir, "consensus_support.rds"))
cons.id <- paste0(as.character(GenomicRanges::seqnames(cons)), "-",
                  GenomicRanges::start(cons), "-", GenomicRanges::end(cons))
rownames(M) <- cons.id; colnames(M) <- samples
cat("union peaks:", nrow(M), "x 10 donors\n")
cat("support distribution:", paste(table(cut(support, c(0, 2, 4, 6, 8, 10))),
                                  collapse = " | "), "\n")

# ---- annotation ----
ann <- read.csv(file.path(out.dir, "peak_annotation.csv"), stringsAsFactors = FALSE)
ann <- ann[!is.na(ann$linked_gene) & ann$linked_gene != "", ]
cat("annotated (linked) peaks:", nrow(ann), "\n")

# ---- FAP RNA pseudo-bulk + DESeq2 fit (RNA side of coupling) ----
meta <- read.csv(file.path(out.dir, "cell_metadata.csv"), stringsAsFactors = FALSE)
meta$bc <- sub("^[A-Za-z]+_[0-9]+_", "", meta$barcode)
qcl <- readRDS(file.path(out.dir, "samples_qc_list.rds"))
coldata2 <- data.frame(row.names = samples, group = grp)
pb.list <- list()
for (s in samples) {
  o <- qcl[[s]]
  sel <- meta$barcode[meta$sample == s & meta$celltype == "FAP"]
  keep <- intersect(meta$bc[meta$sample == s & meta$celltype == "FAP"], colnames(o))
  m <- GetAssayData(o[["RNA"]], layer = "counts")[, keep]
  pb.list[[s]] <- setNames(Matrix::rowSums(m), rownames(m))
  rm(o, m); invisible(gc())
}
rn <- Reduce(intersect, lapply(pb.list, names))
rna.pb <- sapply(pb.list, function(v) v[rn])
rna.pb <- rna.pb[rowSums(rna.pb) > 0, , drop = FALSE]
cat("RNA pseudobulk:", nrow(rna.pb), "genes\n")
dds.r <- DESeqDataSetFromMatrix(rna.pb, coldata2, ~ group)
dds.r <- DESeq(dds.r, quiet = TRUE)
rr <- as.data.frame(results(dds.r, contrast = c("group", "Aged", "Young")))
rna.sig <- setNames(!is.na(rr$padj) & rr$padj < 0.05 &
                      !is.na(rr$log2FoldChange) & abs(rr$log2FoldChange) > 1,
                    rownames(rr))
rna.lfc <- setNames(rr$log2FoldChange, rownames(rr))
cat("RNA fit done;", sum(rna.sig, na.rm = TRUE), "significant DEGs in FAP\n")

# ---- motif families (from rev2 #5) ----
MI <- readRDS(file.path(out.dir, "consensus_motif_matches.rds"))
id2tf <- read.csv(file.path(out.dir, "motif_id_to_tf_name.csv"), stringsAsFactors = FALSE)
tf.of <- setNames(id2tf$tf_name, id2tf$motif_id)
mn <- colnames(MI)
getfam <- function(tfs) { ids <- names(tf.of)[tf.of %in% tfs]; ids <- intersect(ids, mn); ids }
FAMS <- list(
  AP1 = getfam(c("FOS", "FOSB", "FOSL1", "FOSL2", "JUN", "JUNB", "JUND", "BATF", "MAFK", "ATF3", "BACH1", "BACH2")),
  PAR_bZIP_CEBP = getfam(c("DBP", "HLF", "TEF", "NFIL3", "CEBPA", "CEBPB", "CEBPD", "CEBPG")),
  RORE_ROR = getfam(c("NR1D1", "NR1D2", "RORA", "RORB", "RORC")),
  CLOCK_Ebox = getfam(c("ARNTL", "CLOCK", "NPAS2", "BHLHE40", "BHLHE41"))
)

# ---- per-tier DA + coupling + enrichment ----
tiers <- c(10, 8, 6, 4)
res.list <- list(); coup.list <- list(); fam.list <- list()
for (T in tiers) {
  cat("\n######## TIER support >=", T, "########\n")
  sel <- support >= T
  Mt <- M[sel, , drop = FALSE]
  keep <- Matrix::rowSums(Mt >= 5) >= 3
  Mt <- Mt[keep, , drop = FALSE]
  if (nrow(Mt) > 120000) {
    top <- order(Matrix::rowSums(Mt), decreasing = TRUE)[seq_len(120000)]
    Mt <- Mt[sort(top), , drop = FALSE]
  }
  cat("tested peaks:", nrow(Mt), "\n")
  dds <- DESeqDataSetFromMatrix(round(Mt), coldata2, ~ group)
  dds <- DESeq(dds, quiet = TRUE)
  r <- as.data.frame(results(dds, contrast = c("group", "Aged", "Young")))
  r$peak <- rownames(r)
  r <- r[!is.na(r$padj), ]
  n.open <- sum(r$padj < 0.05 & r$log2FoldChange > 0)
  n.closed <- sum(r$padj < 0.05 & r$log2FoldChange < 0)
  n.open1 <- sum(r$padj < 0.05 & r$log2FoldChange > 1)
  n.closed1 <- sum(r$padj < 0.05 & r$log2FoldChange < -1)
  res.list[[as.character(T)]] <- data.frame(tier = T, tested = nrow(r),
    open_p05 = n.open, closed_p05 = n.closed,
    open_LFC1 = n.open1, closed_LFC1 = n.closed1)
  cat("DA: open", n.open, "| closed", n.closed, "| |LFC|>1 open", n.open1,
      "closed", n.closed1, "\n")

  # ---- coupling ----
  ann.t <- ann[ann$peak_id %in% r$peak, ]
  da <- r[r$padj < 0.05, ]
  fg.open <- da$peak[da$log2FoldChange > 0]
  pm <- merge(ann.t[, c("peak_id", "linked_gene")], da[, c("peak", "log2FoldChange")],
              by.x = "peak_id", by.y = "peak")
  make_coup <- function(fg.ids) {
    pmm <- pm[pm$peak_id %in% fg.ids & !is.na(pm$log2FoldChange), ]
    css <- tapply(pmm$log2FoldChange, pmm$linked_gene, mean)
    gg2 <- intersect(names(css), names(rna.lfc))
    rs <- rna.sig[gg2]; rs[is.na(rs)] <- FALSE
    rl <- rna.lfc[gg2]; rl[is.na(rl)] <- 0
    cls <- ifelse(rs & rl > 0, "Coupled_up", ifelse(rs & rl < 0, "Discordant", "Chromatin_primed"))
    data.frame(gene = gg2, chrom_score = round(as.numeric(css[gg2]), 3),
               rna_lfc = round(rl, 3), rna_sig = rs, class = cls)
  }
  coup <- make_coup(fg.open)
  coup1 <- make_coup(da$peak[da$log2FoldChange > 1])   # |LFC|>1 rule (manuscript-style)
  n.chrom <- nrow(coup)
  n.up <- sum(coup$class == "Coupled_up")
  n.pr <- sum(coup$class == "Chromatin_primed")
  n.up1 <- sum(coup1$class == "Coupled_up"); n.chrom1 <- nrow(coup1)
  coup.list[[as.character(T)]] <- coup
  cat("genes linked to age-open DA peaks:", n.chrom, "| Coupled_up:", n.up,
      "(", round(n.up / n.chrom, 3), ") | primed:", n.pr,
      "(", round(n.pr / n.chrom, 3), ")\n")
  cat("|LFC|>1 rule: linked genes:", n.chrom1, "| Coupled_up:", n.up1,
      "(", round(n.up1 / n.chrom1, 3), ") | primed:",
      round(sum(coup1$class == "Chromatin_primed") / n.chrom1, 3), "\n")

  # ---- motif family enrichment (age-open fg vs tested bg) ----
  fg.ix <- match(fg.open, rownames(MI))
  fg.ix <- fg.ix[!is.na(fg.ix)]
  bg.size <- nrow(MI)
  for (fn in names(FAMS)) {
    ix <- match(FAMS[[fn]], mn); ix <- ix[!is.na(ix)]
    inc <- as.vector(Matrix::rowSums(MI[, ix, drop = FALSE]) > 0)
    in.fg <- rep(FALSE, bg.size); in.fg[fg.ix] <- TRUE
    h1 <- sum(inc & in.fg); h0 <- sum(inc & !in.fg)
    n1 <- sum(in.fg); n0 <- bg.size - n1
    or <- (h1 / pmax(n1 - h1, 1)) / (h0 / pmax(n0 - h0, 1))
    p <- pbinom(h1 - 1, n1, (h1 + h0) / (n1 + n0), lower.tail = FALSE)
    fam.list[[paste(T, fn)]] <- data.frame(tier = T, family = fn,
      n_family = sum(inc), hits_fg = h1, fg = n1, bg_hits = h0, bg = n0,
      odds_ratio = round(or, 3), p = signif(p, 3))
  }
  rm(Mt, dds, r, da); invisible(gc())
}

res.all <- do.call(rbind, res.list)
fam.all <- do.call(rbind, fam.list)
cat("\n==== DA counts by tier (FAP) ====\n"); print(res.all, row.names = FALSE)
cat("\n==== family enrichment by tier (age-open fg) ====\n"); print(fam.all, row.names = FALSE)
write.csv(res.all, file.path(rev.dir, "peakfilter_DA_counts_by_tier.csv"), row.names = FALSE)
write.csv(fam.all, file.path(rev.dir, "peakfilter_family_enrichment_by_tier.csv"), row.names = FALSE)
for (T in tiers) {
  coup.list[[as.character(T)]]$tier <- T
}
write.csv(do.call(rbind, coup.list),
          file.path(rev.dir, "peakfilter_coupling_by_tier.csv"), row.names = FALSE)
cat("\nDONE:", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), "min\n")
sink(); sink(type = "message")
