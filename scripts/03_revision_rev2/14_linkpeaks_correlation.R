# ============================================================
# 14: LinkPeaks-style correlation-based peak-gene links
#   (Reviewer minor comment 3: correlation links TOGETHER WITH
#    the 100kb nearest-TSS rule)
#
# Data: GSE268953 = 10x Multiome (paired snRNA+snATAC per nucleus)
# For each cell type (n >= 150 nuclei), for every consensus peak
# (support >= 10) and every gene with a strand-aware TSS within
# 100 kb of the peak, compute Pearson correlation between
#   gene  : log1p(CP10k) expression
#   peak  : fraction of peak counts / total peak counts
# across nuclei. BH-FDR within cell type; supported pair :=
# FDR < 0.05 AND |r| >= 0.1.
# Output:
#   rev2/linkpeaks_pairs_<CT>.csv
#   rev2/linkpeaks_summary_by_celltype.csv
# ============================================================
.libPaths(c("C:/Users/wang/R/win-library/4.5", .libPaths()))
suppressMessages({
  library(Matrix); library(data.table); library(jsonlite)
})
proj     <- "D:/workbuddy/outputs/2026-10-25-20-23-31"
data.dir <- file.path(proj, "data/GSE268953")
out.dir  <- file.path(proj, "results/GSE268953")
rev.dir  <- file.path(out.dir, "rev2")

logf <- file(file.path(proj, "scripts_rev2/log_14_linkpeaks.txt"), open = "wt")
say <- function(...) { cat(..., "\n"); cat(..., "\n", file = logf); flush(logf) }
say("=== START 14 linkpeaks ===", format(Sys.time()))

WINDOW <- 100000L
MIN_N  <- 150
R_MIN  <- 0.1
samples <- c(paste0("Young_", 1:5), paste0("Aged_", 1:5))

## ---------- cell metadata ----------
meta <- fread(file.path(out.dir, "cell_metadata.csv"))
ct.tab <- table(meta$celltype)
cts <- names(ct.tab[ct.tab >= MIN_N])
say("cell types used:", paste(cts, collapse = ", "))

## ---------- consensus peaks (support >= 10) ----------
ann   <- as.data.table(readRDS(file.path(out.dir, "peak_annotation.rds")))
peaks <- readRDS(file.path(out.dir, "consensus_peaks.rds"))
sup   <- readRDS(file.path(out.dir, "consensus_support.rds"))
keep  <- which(sup >= 10)
peaks <- peaks[keep]
ann.k <- ann[keep, ]
say("consensus peaks (support>=10):", length(peaks))

## ---------- refGene TSS table (strand-aware) ----------
fs <- list.files(file.path(proj, "data/annotation"), pattern = "^refGene_chr.*\\.json$", full.names = TRUE)
rg <- rbindlist(lapply(fs, function(f) {
  j <- fromJSON(f, simplifyDataFrame = TRUE)
  if (is.null(j$refGene) || length(j$refGene) == 0) return(NULL)
  as.data.table(j$refGene)[, .(chrom, txStart, txEnd, strand, name2)]
}), fill = TRUE)
setnames(rg, "name2", "symbol", skip_absent = TRUE)
rg <- rg[!is.na(symbol) & symbol != "" & !is.na(txStart)]
tss <- rg[, .(chrom, pos = as.integer(ifelse(strand == "+", txStart + 1L, txEnd))), by = symbol]
tss <- unique(tss)
say("unique gene-TSS records:", nrow(tss))

## ---------- peak x TSS pairs within WINDOW ----------
suppressMessages(library(GenomicRanges))
peaks.gr <- GRanges(as.character(seqnames(peaks)), IRanges(start(peaks), end(peaks)),
                    peak_id = paste0(seqnames(peaks), "-", start(peaks), "-", end(peaks)),
                    peak_idx = seq_along(peaks))
tss.gr <- GRanges(tss$chrom, IRanges(tss$pos, tss$pos), symbol = tss$symbol)
ov <- as.data.table(findOverlaps(peaks.gr, tss.gr, maxgap = WINDOW))
tss.pos.all <- start(tss.gr)
pairs <- data.table(
  peak_idx = ov$queryHits,
  peak_id  = mcols(peaks.gr)$peak_id[ov$queryHits],
  gene     = mcols(tss.gr)$symbol[ov$subjectHits],
  gene_chr = as.character(seqnames(tss.gr))[ov$subjectHits],
  tss_pos  = tss.pos.all[ov$subjectHits]
)
pd <- data.table(peak_id = mcols(peaks.gr)$peak_id,
                 pchr = as.character(seqnames(peaks.gr)),
                 pstart = start(peaks.gr), pend = end(peaks.gr))
pairs <- merge(pairs, pd, by = "peak_id")
pairs[, dist := pmin(abs(pstart - tss_pos), abs(pend - tss_pos))]
# nearest-TSS flag: peak's annotated nearest gene equals this gene
pairs[, is_nearest := ann.k$symbol[peak_idx] == gene]
pairs[, region_class := ann.k$region_class[peak_idx]]
pairs <- pairs[, .(peak_idx, peak_id, gene, gene_chr, dist, is_nearest, region_class)]
say("total peak-TSS pairs within 100kb:", nrow(pairs))
say("unique genes involved:", uniqueN(pairs$gene))

## ---------- accumulate per-celltype count matrices ----------
## NOTE: each sample has its OWN features file (different peak lists and
## row counts), so gene blocks and peak overlaps are matched per sample.
n.genes <- 36601L
read_gz_lines <- function(path) {
  con <- gzfile(path, open = "rt"); on.exit(close(con))
  readLines(con)
}
strsplit_cols <- function(ff) {
  parts <- strsplit(read_gz_lines(ff), "\t", fixed = TRUE)
  list(V1 = vapply(parts, `[`, "", 1), V2 = vapply(parts, `[`, "", 2),
       V3 = vapply(parts, `[`, "", 3), V4 = vapply(parts, `[`, "", 4),
       V5 = as.integer(vapply(parts, `[`, "", 5)), V6 = as.integer(vapply(parts, `[`, "", 6)))
}
std.chr <- paste0("chr", c(1:22, "X", "Y"))

gene.sym <- NULL
acc.g <- setNames(vector("list", length(cts)), cts)
acc.p <- setNames(vector("list", length(cts)), cts)
for (si in seq_along(samples)) {
  s <- samples[si]
  say("reading", s, "...")
  f <- strsplit_cols(file.path(data.dir, paste0("GSE268953_", s, "_features.tsv.gz")))
  if (is.null(gene.sym)) gene.sym <- f$V2[seq_len(n.genes)]
  else stopifnot(identical(gene.sym, f$V2[seq_len(n.genes)]))
  mtx <- as(readMM(gzfile(file.path(data.dir, paste0("GSE268953_", s, "_matrix.mtx.gz")))), "dgCMatrix")   # features x cells
  bcs <- read_gz_lines(file.path(data.dir, paste0("GSE268953_", s, "_barcodes.tsv.gz")))
  meta.s <- meta[sample == s]
  m <- match(meta.s$barcode, paste0(s, "_", bcs))
  stopifnot(!any(is.na(m)))
  colnames(mtx) <- paste0(s, "_", bcs)
  ct.s <- meta.s$celltype
  ## sample-specific peak overlap matrix (consensus x sample peaks, std chr)
  pk.rows.s <- which(f$V3 == "Peaks" & f$V4 %in% std.chr)
  pk.s <- GRanges(f$V4[pk.rows.s], IRanges(f$V5[pk.rows.s], f$V6[pk.rows.s]))
  ovA.s <- as.data.table(findOverlaps(peaks.gr, pk.s))
  A.s <- Matrix::sparseMatrix(i = ovA.s$queryHits, j = ovA.s$subjectHits, x = 1,
                              dims = c(length(peaks.gr), length(pk.rows.s)))
  rm(ovA.s, pk.s)
  for (ct in cts) {
    ii <- which(ct.s == ct)
    if (!length(ii)) next
    sub <- mtx[, m[ii], drop = FALSE]
    g <- sub[seq_len(n.genes), , drop = FALSE]
    p <- as(A.s %*% sub[pk.rows.s, , drop = FALSE], "dgCMatrix")   # consensus x cells
    if (is.null(acc.g[[ct]])) {
      acc.g[[ct]] <- g; colnames(acc.g[[ct]]) <- meta.s$barcode[ii]
      acc.p[[ct]] <- p
    } else {
      new.g <- cbind(acc.g[[ct]], g); colnames(new.g) <- c(colnames(acc.g[[ct]]), meta.s$barcode[ii])
      new.p <- cbind(acc.p[[ct]], p)
      acc.g[[ct]] <- new.g; acc.p[[ct]] <- new.p
    }
    rm(sub, g, p)
  }
  rm(mtx, A.s, f); invisible(gc())
  say("  done", s)
}

## ---------- correlate per cell type / chromosome ----------
summ <- list()
for (ct in cts) {
  say("== cell type:", ct, "n =", ncol(acc.g[[ct]]))
  n <- ncol(acc.g[[ct]])
  # normalize once (sparse)
  tot.g <- colSums(acc.g[[ct]])
  tot.g[tot.g == 0] <- 1
  gn <- t(t(acc.g[[ct]]) / tot.g) * 10000
  # log1p later per chromosome block (dense)
  tot.p <- colSums(acc.p[[ct]])
  tot.p[tot.p == 0] <- 1
  pn <- t(t(acc.p[[ct]]) / tot.p)
  acc.g[[ct]] <- NULL; acc.p[[ct]] <- NULL; invisible(gc())

  pr <- pairs  # all pairs; filter per chromosome
  res.list <- list()
  for (chr in unique(pr$gene_chr)) {
    px <- pr[gene_chr == chr]
    gu <- unique(px$gene)
    pu <- unique(px$peak_id)
    g.rows <- which(gene.sym %in% gu)
    g.present <- gene.sym[g.rows]          # genes actually present in the gene block
    px <- px[gene %in% g.present, ]        # drop genes absent from the 10x annotation
    if (!nrow(px)) next
    gu <- unique(px$gene)
    g.rows <- which(gene.sym %in% gu)
    p.rows <- match(pu, pd$peak_id)
    p.rows <- p.rows[!is.na(p.rows)]
    G <- as.matrix(gn[g.rows, , drop = FALSE]); G <- log1p(G)
    P <- as.matrix(pn[p.rows, , drop = FALSE])
    if (nrow(G) < 2 || nrow(P) < 2 || n < 10) next
    G <- t(scale(t(G))); P <- t(scale(t(P)))
    G[is.na(G)] <- 0; P[is.na(P)] <- 0
    R <- (G %*% t(P)) / (n - 1)
    rm(G, P); invisible(gc())
    # extract pair entries (rows of R follow gene.sym[g.rows] order = gu order
    # only if gu matches; use explicit matching against rownames)
    rownames(G) <- NULL
    gsym.rows <- gene.sym[g.rows]
    g.pos <- match(px$gene, gsym.rows)
    p.pos <- match(px$peak_id, pu)
    stopifnot(!any(is.na(g.pos)), !any(is.na(p.pos)))
    r.v <- R[cbind(g.pos, p.pos)]
    rm(R); invisible(gc())
    t.v <- r.v * sqrt((n - 2) / pmax(1 - r.v^2, 1e-12))
    p.v <- 2 * pt(-abs(t.v), n - 2)
    res.list[[chr]] <- data.table(px, r = r.v, p = p.v)
  }
  res <- rbindlist(res.list)
  res[, fdr := p.adjust(p, method = "BH")]
  res[, supported := fdr < 0.05 & abs(r) >= R_MIN]
  fwrite(res, file.path(rev.dir, sprintf("linkpeaks_pairs_%s.csv", gsub("[/ ]", "_", ct))))
  ## rule-linked pairs: nearest TSS gene, within window, not far intergenic
  rule <- res[is_nearest == TRUE & region_class != "Intergenic(>100kb)"]
  corr.supp <- res[supported == TRUE]
  summ[[ct]] <- data.table(
    celltype = ct, n_nuclei = n,
    n_pairs_tested = nrow(res),
    n_supported = nrow(corr.supp),
    n_rule_pairs = nrow(rule),
    n_rule_supported = rule[, sum(supported)],
    frac_rule_supported = rule[, mean(supported)],
    n_corr_supported_nearest = corr.supp[, sum(is_nearest)],
    frac_corr_supported_nearest = if (nrow(corr.supp)) corr.supp[, mean(is_nearest)] else NA_real_,
    n_rule_genes = uniqueN(rule$gene),
    n_rule_genes_corr_supported = rule[supported == TRUE, uniqueN(gene)],
    frac_rule_genes_corr_supported = if (uniqueN(rule$gene)) rule[supported == TRUE, uniqueN(gene)] / uniqueN(rule$gene) else NA_real_
  )
  say("   supported:", nrow(corr.supp), "/", nrow(res),
      "| rule pairs supported:", rule[, sum(supported)], "/", nrow(rule))
  rm(res, gn, pn, pr); invisible(gc())
}
summ.dt <- rbindlist(summ)
fwrite(summ.dt, file.path(rev.dir, "linkpeaks_summary_by_celltype.csv"))
say("=== DONE 14 ===", format(Sys.time()))
print(summ.dt)
