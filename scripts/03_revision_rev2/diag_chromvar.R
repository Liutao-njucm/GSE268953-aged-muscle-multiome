# diag: test computeDeviations with shared bg on a cell subset
.libPaths(c("C:/Users/wang/R/win-library/4.5", .libPaths()))
suppressMessages({
  library(Matrix); library(chromVAR); library(motifmatchr); library(GenomicRanges)
})
proj <- "D:/workbuddy/outputs/2026-10-25-20-23-31"
out.dir <- file.path(proj, "results/GSE268953")
tmp.dir <- file.path(out.dir, "atac_tmp_unified")
data.dir <- file.path(proj, "data/GSE268953")
meta <- read.csv(file.path(out.dir, "cell_metadata.csv"), stringsAsFactors = FALSE)
meta$bc <- sub("^[A-Za-z]+_[0-9]+_", "", meta$barcode)
cons <- readRDS(file.path(out.dir, "consensus_peaks.rds"))
support <- readRDS(file.path(out.dir, "consensus_support.rds"))
cons <- cons[support == 10]
motif.ix <- readRDS(file.path(tmp.dir, "motif_ix_consensus.rds"))
bg <- readRDS(file.path(tmp.dir, "background_shared.rds"))
cat("motif.ix:", class(motif.ix), "dim:", dim(motif.ix), "\n")
cat("bg:", class(bg), "dim:", dim(bg), "\n")

s <- "Young_1"
f <- read.delim(gzfile(file.path(data.dir, paste0("GSE268953_", s, "_features.tsv.gz"))),
                header = FALSE, stringsAsFactors = FALSE)
peak.rows <- which(f$V3 == "Peaks")
pk.all <- GRanges(f$V4[peak.rows], IRanges(f$V5[peak.rows], f$V6[peak.rows]))
bcs <- readLines(gzfile(file.path(data.dir, paste0("GSE268953_", s, "_barcodes.tsv.gz"))))
m <- Matrix::readMM(gzfile(file.path(data.dir, paste0("GSE268953_", s, "_matrix.mtx.gz"))))
keep.bc <- meta$bc[meta$sample == s]
j <- match(keep.bc, bcs); ok <- !is.na(j)
m <- m[, j[ok], drop = FALSE]
cnt <- as(m[peak.rows, , drop = FALSE], "CsparseMatrix"); rm(m); invisible(gc())
colnames(cnt) <- paste(s, keep.bc[ok], sep = "_")
kin <- as.character(seqnames(pk.all)) %in% paste0("chr", c(1:22, "X", "Y"))
cnt <- cnt[kin, , drop = FALSE]; pk <- pk.all[kin]
ov <- findOverlaps(pk, cons)
A <- sparseMatrix(i = subjectHits(ov), j = queryHits(ov), x = 1,
                  dims = c(length(cons), length(pk)))
agg <- as(A %*% cnt, "CsparseMatrix")
cat("agg:", class(agg), dim(agg), "nnz:", length(agg@x), "\n")
set.seed(1)
sub.cells <- sample(seq_len(ncol(agg)), 500)
agg.small <- agg[, sub.cells, drop = FALSE]
cat("subset:", dim(agg.small), "\n"); flush.console()
t0 <- Sys.time()
dvo <- computeDeviations(object = agg.small, annotations = motif.ix,
                         background_peaks = bg)
cat("deviations done in",
    round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 2), "min\n")
print(dim(assay(dvo, "deviations")))
