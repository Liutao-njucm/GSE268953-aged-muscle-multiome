# ============================================================
# 11_panels_600dpi_rev2.R — render the three revised panels at
#   600 dpi into panels_600dpi/ with the SAME file names that
#   scripts/49_compose_final.py expects, so the composite
#   pipeline picks them up unchanged.
#   Fig2B <- unified chromVAR aging-signature TF heatmap
#   Fig2C <- clock-factor chromatin deviations (replaces the
#            withdrawn chromatin aging score)
#   Fig4C <- motif-family-merged enrichment bubble (replaces
#            per-TF clock decoupling bubble)
# Old panels backed up in panels_600dpi/backup_original_rev1/
# ============================================================
.libPaths(c("C:/Users/wang/R/win-library/4.5", .libPaths()))
suppressMessages({library(ggplot2); library(ggrepel); library(Matrix); library(data.table)})
proj    <- "D:/workbuddy/outputs/2026-10-25-20-23-31"
res     <- file.path(proj, "results/GSE268953")
rev.dir <- file.path(res, "rev2")
pan.dir <- file.path(res, "panels_600dpi")
DPI <- 600

## ============================================================
## Fig 2B — aging-signature TF motif heatmap (UNIFIED chromVAR)
## ============================================================
dat <- readRDS(file.path(res, "motif_activity_merged_unified.rds"))
z <- dat$z; meta <- dat$meta
rownames(meta) <- meta$barcode
sg <- read.csv(file.path(res, "aging_TF_signature.csv"), stringsAsFactors = FALSE)
id2tf <- read.csv(file.path(res, "motif_id_to_tf_name.csv"))
sig.ids <- merge(sg, id2tf, by.x = "motif", by.y = "tf_name", all.x = TRUE)
sig.ids <- sig.ids[!is.na(sig.ids$motif_id) & sig.ids$motif_id %in% rownames(z), ]
sig.ids <- sig.ids[!duplicated(sig.ids$motif_id), ]
cat("2B: signature TFs", nrow(sg), "-> motif IDs", nrow(sig.ids), "\n")

cts <- sort(unique(meta$celltype))
hm <- do.call(rbind, lapply(cts, function(ct) {
  cells <- which(meta$celltype == ct)
  if (length(cells) < 50) return(NULL)
  data.frame(celltype = ct, motif_id = sig.ids$motif_id,
             tf = sig.ids$motif, direction = sig.ids$direction,
             z = rowMeans(z[sig.ids$motif_id, cells, drop = FALSE]))
}))
hm$direction <- factor(hm$direction, c("up_in_Aged", "down_in_Aged"))
hm <- hm[order(hm$direction, hm$tf), ]
hm$lab <- factor(paste0(hm$tf, " (", hm$motif_id, ")"),
                 levels = rev(unique(paste0(hm$tf, " (", hm$motif_id, ")"))))
hm$celltype <- factor(hm$celltype, levels = cts)

p2B <- ggplot(hm, aes(x = celltype, y = lab, fill = z)) +
  geom_tile() +
  scale_fill_gradient2(low = "#2C6FA6", mid = "white", high = "#B22222", name = "deviation z") +
  labs(x = NULL, y = NULL, title = "Aging-signature TF motif activity across cell types") +
  theme_bw(base_size = 10) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        axis.text.y = element_text(size = 5.2))
ggsave(file.path(pan.dir, "aging_TF_heatmap_600.png"), p2B,
       width = 8.5, height = 8, dpi = DPI)
cat("2B done\n")

## ============================================================
## Fig 2C — clock-factor chromatin deviations (donor level, FAP)
## ============================================================
fap.idx <- which(meta$celltype == "FAP")
fap.cells <- rownames(meta)[fap.idx]
smp <- meta$sample[fap.idx]
donors <- unique(smp)
D <- sparseMatrix(i = match(smp, donors), j = seq_along(smp), x = 1,
                  dims = c(length(donors), length(fap.cells)))
cnt <- Matrix::rowSums(D)
Mfap <- as.matrix(z[, fap.cells] %*% t(D)); Mfap <- sweep(Mfap, 2, cnt, "/")
colnames(Mfap) <- donors

fam.list <- list(
  NR1D1 = "MA1531.2", NR1D2 = "MA1532.2",
  CLOCK = "MA0819.3", RORA = "MA0071.1",
  DBP = "MA0639.2", TEF = "MA0843.2", HLF = "MA0043.4", NFIL3 = "MA0025.3")
fam.order <- names(fam.list)
grp <- factor(ifelse(grepl("^Aged", donors), "Aged", "Young"), c("Young", "Aged"))

plot.df <- do.call(rbind, lapply(fam.order, function(tf) {
  v <- Mfap[fam.list[[tf]], ]
  data.frame(tf = tf, donor = donors, group = grp, devz = v)
}))
pvals <- sapply(fam.order, function(tf) t.test(Mfap[fam.list[[tf]], ] ~ grp)$p.value)
pvals <- p.adjust(pvals, "BH")
lab.df <- data.frame(tf = fam.order, p = pvals)
lab.df$plab <- ifelse(lab.df$p < 0.001, formatC(lab.df$p, format = "e", digits = 1),
                      ifelse(lab.df$p < 0.05, paste0("p=", round(lab.df$p, 3)), "ns"))

p2C <- ggplot(plot.df, aes(group, devz, fill = group)) +
  geom_boxplot(outlier.size = 0, alpha = 0.35, width = 0.55) +
  geom_jitter(size = 2, width = 0.12, colour = "grey15") +
  facet_wrap(~ factor(tf, levels = fam.order), nrow = 1) +
  scale_fill_manual(values = c(Young = "#4C9BE8", Aged = "#E8604C"), name = NULL) +
  geom_text(data = lab.df, aes(label = plab), x = 1.5, y = Inf, vjust = 1.6,
            size = 3.2, inherit.aes = FALSE) +
  labs(title = "Clock-factor chromatin deviations in FAP (unified chromVAR)",
       subtitle = "Each dot = one donor (5 v 5); BH-adjusted Welch p. NR1D1/NR1D2 rise in aged FAP; CLOCK unchanged.",
       x = NULL, y = "deviation z (donor mean)") +
  theme_bw(base_size = 11) +
  theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(),
        strip.background = element_blank(), strip.text = element_text(face = "bold"))
ggsave(file.path(pan.dir, "chromatin_aging_score_by_celltype_600.png"), p2C,
       width = 10, height = 4.2, dpi = DPI)
cat("2C done | p-values:\n"); print(setDT(lab.df))

## ============================================================
## Fig 4C — motif FAMILY merged enrichment bubble (rev2)
## ============================================================
fam <- fread(file.path(rev.dir, "fap_family_enrichment.csv"))
fam.map <- data.table(
  ids = c("MA0639.2;MA0843.2;MA0043.4;MA0025.3",
          "MA0838.1;MA0102.5;MA0466.4;MA0836.3;MA1636.2",
          "MA1532.2;MA1531.2",
          "MA0071.1;MA0072.2;MA1150.2;MA1151.2",
          "MA0636.1;MA0464.3;MA0819.3"),
  label = c("PAR-bZIP\n(DBP/HLF/TEF/NFIL3)",
            "CEBP\n(C/EBPa-e)",
            "RORE\n(NR1D1/2)",
            "ROR\n(RORA/B/G)",
            "CLOCK:E-box\n(CLOCK/BMAL)"))
dds.res <- fread(file.path(res, "deg", "DEG_FAP.csv"))
setnames(dds.res, make.names(names(dds.res)))
tf.lfc <- dds.res[, .(gene, rna_lfc = log2FoldChange, rna_padj = padj)]
primary.tf <- data.table(label = fam.map$label,
  tf = c("DBP", "CEBPB", "NR1D1", "RORA", "CLOCK"))

d <- fam[direction == "up"]
d[, ids := family]
d <- merge(d, fam.map, by = "ids")
d <- merge(d, primary.tf, by = "label")
d <- merge(d, tf.lfc, by.x = "tf", by.y = "gene", all.x = TRUE)
d[, sig := fdr < 0.05]
# static label placement: 5 fixed points -> fully deterministic (no repel)
d[, lab_h := fcase(label %like% "^CEBP", 1,
                   label %like% "^CLOCK:E-box", 0, default = 0.5)]
d[, lab_v := fcase(label %like% "^CLOCK:E-box", 0.5, default = 0)]
d[, lab_x := fcase(label %like% "^CEBP", odds_ratio - 0.09,
                   label %like% "^CLOCK:E-box", odds_ratio + 0.06,
                   default = odds_ratio)]
d[, lab_y := fcase(label %like% "^CLOCK:E-box", -0.10,
                   default = rna_lfc + 0.14)]

p4C <- ggplot(d, aes(odds_ratio, rna_lfc)) +
  geom_hline(yintercept = 0, linetype = 2, colour = "grey40") +
  geom_vline(xintercept = 1, linetype = 2, colour = "grey40") +
  geom_point(aes(size = hits_fg, colour = sig), alpha = 0.85) +
  scale_colour_manual(values = c(`TRUE` = "#C0392B", `FALSE` = "grey55"),
                      labels = c(`TRUE` = "FDR < 0.05", `FALSE` = "ns"), name = NULL) +
  geom_text(aes(x = lab_x, y = lab_y,
                label = paste0(label, " (OR=", round(odds_ratio, 2), ")"),
                hjust = lab_h, vjust = lab_v),
            size = 3.1, lineheight = 0.95) +
  scale_size_continuous(range = c(3, 9), name = "DA peaks with\nfamily motif") +
  labs(x = "Motif-family enrichment in FAP age-open enhancers (odds ratio)",
       y = "Primary TF mRNA change in aged FAP (log2FC)",
       title = "Redundancy-merged clock motif families: CEBP element dominates",
       subtitle = "Complete-linkage PWM clustering (corr >= 0.6)\nBinomial enrichment vs all tested peaks") +
  theme_bw(base_size = 11) +
  theme(legend.box.margin = margin(0, 0, 0, 5))
ggsave(file.path(pan.dir, "clock_TF_decoupling_FAP_600.png"), p4C,
       width = 7, height = 5.2, dpi = DPI)
cat("4C done\n")
print(d[, .(label, tf, odds_ratio = round(odds_ratio, 2), fdr = signif(fdr, 3),
            rna_lfc = round(rna_lfc, 2))])
