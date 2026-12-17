# =============================================================================
# fig4C_lollipop.R                                               (Fig. 4C)
# -----------------------------------------------------------------------------
# PURPOSE: redraw Fig. 4C (MO vs VLO divergence per cluster) from the pseudobulk
# results of 01_pseudobulk_DE.R, in the style of the original figure: excitatory and
# inhibitory clusters in separate panels, sorted by number of DEGs.
#
# DEG count = column n_DEG of DEG_summary.csv = THE DEG RULE (config/settings.R).
# (The previous version of this script used the FDR-only count by mistake.)
#
# INPUT : results/snrnaseq/MO_vs_VLO_DE/DEG_summary.csv (01_pseudobulk_DE.R)
# OUTPUT: results/snrnaseq/fig4C/lollipop_MO_vs_VLO.pdf / .png
# RUN TIME: Seconds.
# =============================================================================

source(here::here("snrnaseq", "R", "helpers.R"))

# ---- EDIT THIS BLOCK --------------------------------------------------------
in_file   <- file.path(results_root, "MO_vs_VLO_DE/DEG_summary.csv")
title     <- "Cluster Divergence Between MO and VLO"
point_col <- "#F26B4F"     # orange-red like the original figure
out_dir   <- res_dir("fig4C")
# -----------------------------------------------------------------------------

# ==== BLOCK 1: read counts, order clusters ====================================
df <- read.csv(in_file); df <- df[!is.na(df$n_DEG), ]
df$group <- factor(ifelse(df$object == "Excitatory", "Excitatory\nneurons", "Inhibitory\nneurons"),
                   levels = c("Excitatory\nneurons", "Inhibitory\nneurons"))
df$cluster <- ifelse(df$object == "Inhibitory", toupper(df$cluster), df$cluster)   # PVALB, SST ...
df <- df %>% arrange(group, n_DEG)                      # largest at the top of each panel
df$cluster <- factor(df$cluster, levels = unique(df$cluster))

# ==== BLOCK 2: plot and save ===================================================
p <- ggplot(df, aes(n_DEG, cluster)) +
  geom_segment(aes(x = 0, xend = n_DEG, yend = cluster), colour = "grey70") +
  geom_point(colour = point_col, size = 3.5) +
  facet_grid(group ~ ., scales = "free_y", space = "free_y", switch = "y") +
  scale_x_continuous(expand = expansion(mult = c(0, 0.05)), limits = c(0, NA)) +
  labs(title = title, x = "# of DEGs", y = NULL,
       subtitle = sprintf("pseudobulk limma-voom, paired by mouse\nFDR < %g, |log2FC| > %g, detected in >= %d%% of nuclei",
                          fdr_cutoff, lfc_cutoff, round(100 * min_pct_detect))) +
  theme_minimal(base_size = 13) +
  theme(strip.placement = "outside", strip.text.y.left = element_text(angle = 90, size = 12),
        panel.grid.minor = element_blank(), panel.grid.major.y = element_blank(), panel.spacing = unit(0.8, "lines"),
        plot.title.position = "plot", plot.title = element_text(hjust = 0.5),
        plot.subtitle = element_text(hjust = 0.5, size = 9, colour = "grey40"))
ggsave(file.path(out_dir, "lollipop_MO_vs_VLO.pdf"), p, width = 5.5, height = 4.5)
ggsave(file.path(out_dir, "lollipop_MO_vs_VLO.png"), p, width = 5.5, height = 4.5, dpi = 300)
print(df[, c("object", "cluster", "n_nuclei", "n_DEG", "n_DEG_MO", "n_DEG_VLO")])
