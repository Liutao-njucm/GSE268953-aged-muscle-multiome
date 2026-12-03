# ============================================================
# rev2 figure: Fig 2B redraw - aging-signature TF motif activity
#   from UNIFIED chromVAR (single peak set + shared background).
#   Same design as original: signature TF rows x cell type cols,
#   donor-averaged deviation z, blue-white-red tiles.
# Output: figures/fig2b_aging_TF_heatmap_unified.png (300 dpi)
# ============================================================
.libPaths(c("C:/Users/wang/R/win-library/4.5", .libPaths()))
suppressMessages({library(ggplot2)})
proj <- "D:/workbuddy/outputs/2026-10-25-20-23-31"
out.dir <- file.path(proj, "results/GSE268953")

dat <- readRDS(file.path(out.dir, "motif_activity_merged_unified.rds"))
z <- dat$z; meta <- dat$meta
rownames(meta) <- meta$barcode
sig <- read.csv(file.path(out.dir, "aging_TF_signature.csv"), stringsAsFactors = FALSE)
id2tf <- read.csv(file.path(out.dir, "motif_id_to_tf_name.csv"))
sig.ids <- merge(sig, id2tf, by.x = "motif", by.y = "tf_name", all.x = TRUE)
sig.ids <- sig.ids[!is.na(sig.ids$motif_id) & sig.ids$motif_id %in% rownames(z), ]
sig.ids <- sig.ids[!duplicated(sig.ids$motif_id), ]
cat("signature TFs:", nrow(sig), "-> motif IDs in unified matrix:", nrow(sig.ids), "\n")

# donor-averaged z per cell type
cts <- sort(unique(meta$celltype))
hm <- do.call(rbind, lapply(cts, function(ct) {
  cells <- rownames(meta)[meta$celltype == ct]
  if (length(cells) < 50) return(NULL)
  data.frame(celltype = ct, motif_id = sig.ids$motif_id,
             tf = sig.ids$motif, direction = sig.ids$direction,
             z = rowMeans(z[sig.ids$motif_id, cells, drop = FALSE]))
}))
# order: up block then down block; within block by TF name; label rows "TF (ID)"
hm$direction <- factor(hm$direction, c("up_in_Aged", "down_in_Aged"))
hm <- hm[order(hm$direction, hm$tf), ]
hm$lab <- paste0(hm$tf, " (", hm$motif_id, ")")
hm$lab <- factor(hm$lab, levels = rev(unique(hm$lab)))
hm$celltype <- factor(hm$celltype, levels = cts)

p <- ggplot(hm, aes(x = celltype, y = lab, fill = z)) +
  geom_tile() +
  scale_fill_gradient2(low = "#2C6FA6", mid = "white", high = "#B22222", name = "deviation z") +
  labs(x = NULL, y = NULL,
       title = "Aging-signature TF motif activity across cell types",
       subtitle = "Unified chromVAR: single 45,709-peak set + 25 shared GC/accessibility-matched backgrounds") +
  theme_bw(base_size = 10) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        axis.text.y = element_text(size = 5.5))
ggsave(file.path(out.dir, "figures/fig2b_aging_TF_heatmap_unified.png"), p,
       width = 8.5, height = 8, dpi = 300)
cat("saved fig2b_aging_TF_heatmap_unified.png | rows:", length(unique(hm$lab)),
    "| cols:", length(cts), "\n")
