# =============================================================================
# bootstrap_plot.R                                 (figure for 04_bootstrap_downsampling.R)
# -----------------------------------------------------------------------------
# PURPOSE: figure of the equal-size bootstrap (04_bootstrap_downsampling.R), in the style of the
# Fig. 4C lollipop: one row per cluster, excitatory / inhibitory panels,
# small grey dots = the individual iterations, big dot = mean, bar = 95% interval.
#
# INPUT : results/snrnaseq/bootstrap/bootstrap_all_iterations.csv (04_bootstrap_downsampling.R)
# OUTPUT: results/snrnaseq/bootstrap/bootstrap_MO_vs_VLO.pdf / .png
# RUN TIME: Seconds.
# =============================================================================

source(here::here("snrnaseq", "R", "helpers.R"))

# ---- EDIT THIS BLOCK --------------------------------------------------------
in_dir    <- file.path(results_root, "bootstrap")
point_col <- "#F26B4F"
title     <- "MO vs VLO divergence at equal cluster size"
# -----------------------------------------------------------------------------

# ==== BLOCK 1: read iterations, summarise =====================================
it <- read.csv(file.path(in_dir, "bootstrap_all_iterations.csv"))
n_per_sample <- if (file.exists(file.path(in_dir, "n_per_sample.txt"))) readLines(file.path(in_dir, "n_per_sample.txt")) else "?"
it$group <- factor(ifelse(it$object == "Excitatory", "Excitatory\nneurons", "Inhibitory\nneurons"),
                   levels = c("Excitatory\nneurons", "Inhibitory\nneurons"))
it$cluster <- ifelse(it$object == "Inhibitory", toupper(it$cluster), it$cluster)
summ <- it %>% group_by(group, cluster) %>%
  summarise(mean = mean(n_DEG), lower = quantile(n_DEG, 0.025), upper = quantile(n_DEG, 0.975), n_iter = n(), .groups = "drop") %>%
  arrange(group, mean)
summ$cluster <- factor(summ$cluster, levels = unique(summ$cluster))
it$cluster   <- factor(it$cluster, levels = levels(summ$cluster))

# ==== BLOCK 2: plot and save ===================================================
p <- ggplot() +
  geom_jitter(data = it, aes(n_DEG, cluster), height = 0.15, width = 0, colour = "grey75", size = 0.6) +
  geom_errorbarh(data = summ, aes(y = cluster, xmin = lower, xmax = upper), height = 0, linewidth = 0.8) +
  geom_point(data = summ, aes(mean, cluster), colour = point_col, size = 3.5) +
  facet_grid(group ~ ., scales = "free_y", space = "free_y", switch = "y") +
  scale_x_continuous(limits = c(0, NA), expand = expansion(mult = c(0, 0.05))) +
  labs(title = title, x = "# of DEGs per iteration", y = NULL,
       subtitle = sprintf("%s nuclei per mouse x region (8 samples), %d iterations\nFDR < %g, |log2FC| > %g, detected in >= %d%%; dot = mean, bar = 95%% interval",
                          n_per_sample, max(summ$n_iter), fdr_cutoff, lfc_cutoff, round(100 * min_pct_detect))) +
  theme_minimal(base_size = 13) +
  theme(strip.placement = "outside", strip.text.y.left = element_text(angle = 90, size = 12),
        panel.grid.minor = element_blank(), panel.grid.major.y = element_blank(), panel.spacing = unit(0.8, "lines"),
        plot.title.position = "plot", plot.title = element_text(hjust = 0.5),
        plot.subtitle = element_text(hjust = 0.5, size = 9, colour = "grey40"))
ggsave(file.path(in_dir, "bootstrap_MO_vs_VLO.pdf"), p, width = 5.5, height = 4.8)
ggsave(file.path(in_dir, "bootstrap_MO_vs_VLO.png"), p, width = 5.5, height = 4.8, dpi = 300)
print(as.data.frame(summ %>% arrange(desc(mean))))
