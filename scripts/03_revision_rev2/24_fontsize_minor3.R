# ============================================================
# rev2 #24 (Reviewer 3, Minor 3): larger fonts in Fig 2b, 3c, 5c
#   Strategy: source the existing panel scripts with patched
#   font sizes (and the corrected 19-27 y label in 3c), so all
#   geometry/data stay identical.
#   2b: scripts/112_final_polish.R section 2 (heatmap)
#   3c: scripts/117_fig3c_only.R
#   5c: scripts/55_redraw_5c.R
# ============================================================
.libPaths(c("C:/Users/wang/R/win-library/4.5", .libPaths()))
proj <- "D:/workbuddy/outputs/2026-10-25-20-23-31"
pan.dir <- file.path(proj, "results/GSE268953/panels_600dpi")
DPI <- 600

patch <- function(txt, reps) {
  for (i in seq(1, length(reps) - 1, by = 2)) {
    txt <- gsub(reps[i], reps[i + 1], txt, fixed = TRUE)
  }
  txt
}

## ---- Fig 3c: per-donor clock expression (117) ----
s117 <- readLines(file.path(proj, "scripts/117_fig3c_only.R"), warn = FALSE)
s117 <- paste(s117, collapse = "\n")
s117 <- patch(s117, c(
  c("Young (20-27 y)", "Young (19-27 y)"),
  c("theme_bw(base_size = 9)", "theme_bw(base_size = 11.5)"),
  c("axis.text.x = element_text(angle = 45, hjust = 1, size = 7)",
    "axis.text.x = element_text(angle = 45, hjust = 1, size = 9.5)"),
  c("plot.subtitle = element_text(size = 7.5)", "plot.subtitle = element_text(size = 9)"),
  c("size = 2, alpha = 0.8", "size = 2.4, alpha = 0.8"),
  c("width = 10.5, height = 4.8, dpi = DPI", "width = 11.5, height = 5.4, dpi = DPI")))
eval(parse(text = s117)); cat("3c re-rendered with larger fonts\n")

## ---- Fig 2b: TF motif heatmap (112 section 2 only) ----
s112 <- readLines(file.path(proj, "scripts/112_final_polish.R"), warn = FALSE)
i1 <- grep("## ---- .{0,3} Fig 2B", s112)[1]
i2 <- grep("aging_TF_heatmap_600.png", s112)[1]
blk <- paste(s112[i1:i2], collapse = "\n")
blk <- patch(blk, c(
  c("axis.text.y = element_text(size = 5.2)", "axis.text.y = element_text(size = 7)"),
  c("theme_bw(base_size = 10)", "theme_bw(base_size = 11)"),
  c("axis.text.x = element_text(angle = 45, hjust = 1)",
    "axis.text.x = element_text(angle = 45, hjust = 1, size = 10.5)"),
  c("width = 8.5, height = 8, dpi = DPI", "width = 9.5, height = 9.2, dpi = DPI"),
  c("size = 2.9", "size = 3.2")))
# the block references res/pan.dir/DPI defined at top of 112
res <- file.path(proj, "results/GSE268953")
eval(parse(text = blk)); cat("2b re-rendered with larger fonts\n")

## ---- Fig 5c: clock-locus tracks (55) ----
s55 <- readLines(file.path(proj, "scripts/55_redraw_5c.R"), warn = FALSE)
s55 <- paste(s55, collapse = "\n")
s55 <- patch(s55, c(
  c("base_size = 7.5", "base_size = 10"),
  c("axis.text.y  = element_text(size = 5.6, colour = \"grey25\")",
    "axis.text.y  = element_text(size = 8, colour = \"grey25\")"),
  c("axis.title.y = element_text(size = 6.2, colour = \"grey20\")",
    "axis.title.y = element_text(size = 8.5, colour = \"grey20\")"),
  c("axis.text.x  = element_text(size = 5.8, colour = \"grey25\")",
    "axis.text.x  = element_text(size = 8, colour = \"grey25\")"),
  c("axis.title.x = element_text(size = 6.2, colour = \"grey20\")",
    "axis.title.x = element_text(size = 8.5, colour = \"grey20\")"),
  c("plot.title    = element_text(size = 8.6, face = \"bold\", hjust = 0)",
    "plot.title    = element_text(size = 11.5, face = \"bold\", hjust = 0)"),
  c("plot.subtitle = element_text(size = 6.0, colour = \"grey25\", hjust = 0)",
    "plot.subtitle = element_text(size = 8.2, colour = \"grey25\", hjust = 0)"),
  c("size = 2.4, colour = col, fontface = \"bold\"",
    "size = 3.6, colour = col, fontface = \"bold\""),
  c("size = 2.5, colour = \"grey10\", fontface = \"bold\"",
    "size = 3.7, colour = \"grey10\", fontface = \"bold\""),
  c("size = 2.4, colour = \"grey30\", hjust = 0.5",
    "size = 3.6, colour = \"grey30\", hjust = 0.5"),
  c("size = 2.5, colour = \"grey30\", hjust = 0.5",
    "size = 3.6, colour = \"grey30\", hjust = 0.5"),
  c("size = 2.5, colour = \"grey15\"", "size = 3.6, colour = \"grey15\""),
  c("size = 2.3, colour = \"grey30\"", "size = 3.4, colour = \"grey30\""),
  c("label = \"TSS\", hjust = 0.5, vjust = 0,\n             size = 2.5",
    "label = \"TSS\", hjust = 0.5, vjust = 0,\n             size = 3.7"),
  c("width = 9.6, height = 9.2, dpi = DPI", "width = 11, height = 10.8, dpi = DPI")))
eval(parse(text = s55)); cat("5c re-rendered with larger fonts\n")
