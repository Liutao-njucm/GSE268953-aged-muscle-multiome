# ============================================================
# rev2 figure: NEW Fig S6 - power-aware null model
#   Distribution of the "chromatin-primed-looking" fraction under
#   COMPLETE COUPLING (true RNA LFC = chromatin effect size),
#   simulated 500x with real baseMean/dispersion/size factors and
#   the identical 5v5 Wald test + BH burden, vs the observed 90.3%.
# Output: figures/figS6_power_null_model.png (300 dpi)
# ============================================================
.libPaths(c("C:/Users/wang/R/win-library/4.5", .libPaths()))
suppressMessages({library(ggplot2)})
proj <- "D:/workbuddy/outputs/2026-10-25-20-23-31"
out.dir <- file.path(proj, "results/GSE268953")
rev.dir <- file.path(out.dir, "rev2")

it <- read.csv(file.path(rev.dir, "power_sim_iterations.csv"))
# "primed-looking" of all 596 targets = 1 - detected_fraction_of_all
it$primed_looking <- 1 - it$detected_fraction_of_all
obs <- 1 - 57 / 596
q <- quantile(it$primed_looking, c(0.025, 0.5, 0.975))
p.emp <- mean(it$primed_looking >= obs)
cat(sprintf("null: median %.3f | 95%% CI [%.3f, %.3f] | P(null >= obs) = %.4f\n",
            q[2], q[1], q[3], p.emp))

p <- ggplot(it, aes(primed_looking)) +
  geom_histogram(bins = 40, fill = "#5B8DB8", colour = "white", alpha = 0.9) +
  geom_vline(xintercept = obs, colour = "#C0392B", linewidth = 1) +
  annotate("text", x = obs - 0.012, y = Inf, hjust = 1, vjust = 1.6, size = 3.6,
           colour = "#C0392B", label = sprintf("observed 90.4%%\nP(null >= obs) = %.3f", p.emp)) +
  annotate("text", x = q[2], y = -Inf, vjust = -0.8, hjust = 0.5, size = 3.4,
           label = sprintf("null median %.1f%%\n95%% CI [%.1f, %.1f]%%", 100 * q[2], 100 * q[1], 100 * q[3])) +
  labs(title = "Power-aware null: how much decoupling does sampling alone produce?",
       subtitle = "500 simulations of complete coupling (RNA log2FC = chromatin effect size),\nreal baseMean/dispersion/size factors, identical 5v5 Wald test + BH burden",
       x = "Fraction of 596 age-open-enhancer genes appearing 'chromatin-primed'",
       y = "Null simulations") +
  theme_bw(base_size = 11) +
  theme(plot.margin = margin(10, 12, 12, 8))
ggsave(file.path(out.dir, "figures/figS6_power_null_model.png"), p,
       width = 7.5, height = 4.6, dpi = 300)
cat("saved figS6_power_null_model.png\n")
