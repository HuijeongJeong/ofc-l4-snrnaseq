# =============================================================================
# 03_DEGs_vs_cluster_size.R              (cluster-size control 1: regression)
# -----------------------------------------------------------------------------
# PURPOSE: bigger clusters give more statistical power, so they can get more
# DEGs just because of their size. To separate divergence from size:
#   1. fit a straight line: number of DEGs ~ number of nuclei (log10 scale)
#   2. each cluster's RESIDUAL = distance above (+) or below (-) the line
#      = MO/VLO divergence beyond what its size predicts.
#
# INPUT : results/snrnaseq/MO_vs_VLO_DE/DEG_summary.csv (01_pseudobulk_DE.R), column n_DEG
# OUTPUT: results/snrnaseq/DEG_vs_size/DEG_vs_nuclei_residuals.csv / .pdf
# RUN TIME: Seconds.
# =============================================================================

source(here::here("snrnaseq", "R", "helpers.R"))

# ---- EDIT THIS BLOCK --------------------------------------------------------
in_file <- file.path(results_root, "MO_vs_VLO_DE/DEG_summary.csv")
use_log_nuclei <- TRUE   # x = log10(# nuclei); power grows roughly with the log of sample size
out_dir <- res_dir("DEG_vs_size")
# -----------------------------------------------------------------------------

# ==== BLOCK 1: linear model and residuals ======================================
df <- read.csv(in_file); df <- df[!is.na(df$n_DEG), ]
df$x <- if (use_log_nuclei) log10(df$n_nuclei) else df$n_nuclei
fit <- lm(n_DEG ~ x, data = df); print(summary(fit))
df$expected_nDEG <- round(fitted(fit), 1)
df$residual      <- round(resid(fit), 1)          # observed - expected
df$std_residual  <- round(rstandard(fit), 2)      # in SD units; |value| > 2 is notable
df <- df[order(-df$residual), ]
cols <- c("object", "cluster", "n_nuclei", "n_DEG", "expected_nDEG", "residual", "std_residual")
write.csv(df[, cols], file.path(out_dir, "DEG_vs_nuclei_residuals.csv"), row.names = FALSE)
print(df[, cols])

# ==== BLOCK 2: figures (scatter with line; residual bar plot) ==================
p1 <- ggplot(df, aes(x, n_DEG)) + geom_smooth(method = "lm", se = TRUE, colour = "black", linewidth = 0.5) +
  geom_point(aes(colour = object), size = 3) + geom_text(aes(label = cluster), size = 3, vjust = -0.8) +
  labs(x = ifelse(use_log_nuclei, "log10(number of nuclei in cluster)", "number of nuclei in cluster"),
       y = "# MO vs VLO DEGs", title = "DEGs vs cluster size", subtitle = sprintf("R^2 = %.2f", summary(fit)$r.squared)) +
  theme_classic()
p2 <- ggplot(df, aes(reorder(cluster, residual), residual, fill = residual > 0)) + geom_col() + coord_flip() +
  scale_fill_manual(values = c(`TRUE` = "#d62728", `FALSE` = "#1f77b4"), guide = "none") +
  labs(x = NULL, y = "residual (# DEGs above / below expectation)", title = "Size-corrected MO vs VLO divergence") +
  theme_minimal()
pdf(file.path(out_dir, "DEG_vs_nuclei_residuals.pdf"), width = 6, height = 5); print(p1); print(p2); dev.off()
