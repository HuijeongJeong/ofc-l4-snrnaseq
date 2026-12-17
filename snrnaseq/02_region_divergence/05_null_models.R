# =============================================================================
# 05_null_models.R                    (false-positive check for MO vs VLO DEGs)
# -----------------------------------------------------------------------------
# PURPOSE: how many DEGs does the pseudobulk pipeline find when the MO/VLO labels
# carry no information? Any DEG found then is a false positive. Two null models,
# both run through exactly the same test and DEG rule as the real labels:
#   a) SAMPLE SWAP: MO <-> VLO labels swapped for half of the mice (every balanced
#      arrangement; with 4 mice there are 3). A real, consistent region difference
#      cancels out, but sample-to-sample (library) noise stays -> the strict null.
#   b) CELL SHUFFLE: within each mouse, nuclei are pooled and randomly re-split
#      into fake "MO" and "VLO" groups of the original sizes. Removes every
#      difference, including library noise -> a lenient null.
# Estimated false fraction per cluster ~ sample-swap DEGs / real DEGs.
# (Neither null can test technical MO-vs-VLO library differences: those are tied
#  to the region labels in every mouse; see 01_preprocessing for ambient RNA.)
#
# INPUT : objects in config/settings.R, results/snrnaseq/decontX, results/snrnaseq/ambient
# OUTPUT: results/snrnaseq/null_models/ null_nDEG.csv, null_summary.csv,
#         real_vs_null_pseudobulk.pdf/.png
# HOW TO RUN: from the repository root, ~5-10 min.
# =============================================================================

source(here::here("snrnaseq", "R", "helpers.R"))

# ---- EDIT THIS BLOCK --------------------------------------------------------
n_shuffles <- 10     # random cell-level shuffles per cluster
seed    <- 1
out_dir <- res_dir("null_models")
# -----------------------------------------------------------------------------
set.seed(seed)
ambient <- read_ambient()
rows <- list()

for (obj_name in names(objects)) {
  # ==== BLOCK 1: load one object =============================================
  dat <- load_mouse(objects[[obj_name]]); counts <- dat$counts; md <- dat$md

  for (cl in levels(md$cluster)) {
    in_cl <- which(md$cluster == cl)
    mice  <- mice_with_both_regions(md$mouse[in_cl], md$region[in_cl])
    if (length(mice) < 3) { message(sprintf("  %-12s skipped", cl)); next }
    use <- in_cl[md$mouse[in_cl] %in% mice]
    mouse <- md$mouse[use]; region <- md$region[use]

    # ==== BLOCK 2: label arrangements: real, cell shuffles, balanced sample swaps ==
    k <- length(mice)
    swaps <- cbind(FALSE, as.matrix(expand.grid(rep(list(c(FALSE, TRUE)), k - 1))))
    swaps <- swaps[rowSums(swaps) == floor(k / 2), , drop = FALSE]; colnames(swaps) <- mice
    runs <- c(list(list(type = "real", id = 0)),
              lapply(seq_len(n_shuffles), function(i) list(type = "cell shuffle", id = i)),
              lapply(seq_len(nrow(swaps)), function(i) list(type = "sample swap", id = i)))

    # ==== BLOCK 3: run the test + DEG rule on every arrangement =====================
    for (run in runs) {
      reg <- region
      if (run$type == "cell shuffle") {
        for (m in mice) { ix <- which(mouse == m); reg[ix] <- reg[ix][sample.int(length(ix))] }
      } else if (run$type == "sample swap") {
        sw <- unname(swaps[run$id, mouse]); reg <- ifelse(sw, ifelse(region == "MO", "VLO", "MO"), region)
      }
      pb  <- make_pseudobulk(counts[, use, drop = FALSE], paste(mouse, reg, sep = "__"))
      res <- run_limma_voom(pb, sub("__.*", "", colnames(pb)), sub(".*__", "", colnames(pb)))
      res <- annotate_degs(res, counts, use[reg == "VLO"], use[reg == "MO"], ambient)
      rows[[length(rows) + 1]] <- data.frame(object = obj_name, cluster = cl, n_nuclei = length(use),
                                             type = run$type, run = run$id, n_DEG = sum(res$is_DEG))
    }
    r <- tail(bind_rows(rows), length(runs))
    message(sprintf("  %-12s real %d | sample swaps %s | cell shuffles mean %.1f", cl, r$n_DEG[r$type == "real"],
                    paste(r$n_DEG[r$type == "sample swap"], collapse = ","), mean(r$n_DEG[r$type == "cell shuffle"])))
  }
  rm(dat, counts, md); invisible(gc())
}

# ==== BLOCK 4: save tables ======================================================
df <- bind_rows(rows)
write.csv(df, file.path(out_dir, "null_nDEG.csv"), row.names = FALSE)
summ <- df %>% group_by(object, cluster, n_nuclei) %>%
  summarise(real_nDEG = n_DEG[type == "real"], sample_swap_mean = mean(n_DEG[type == "sample swap"]),
            sample_swap_max = max(n_DEG[type == "sample swap"]), cell_shuffle_mean = mean(n_DEG[type == "cell shuffle"]),
            est_false_fraction = round(sample_swap_mean / pmax(real_nDEG, 1), 3), .groups = "drop") %>%
  arrange(desc(real_nDEG))
write.csv(summ, file.path(out_dir, "null_summary.csv"), row.names = FALSE)
print(as.data.frame(summ))

# ==== BLOCK 5: figure ===========================================================
df$cluster <- ifelse(df$object == "Inhibitory", toupper(df$cluster), df$cluster)
ord <- df %>% filter(type == "real") %>% arrange(object == "Excitatory", n_DEG) %>% pull(cluster)
df$cluster <- factor(df$cluster, levels = unique(ord))
df$group <- factor(ifelse(df$object == "Excitatory", "Excitatory\nneurons", "Inhibitory\nneurons"),
                   levels = c("Excitatory\nneurons", "Inhibitory\nneurons"))
df$type <- factor(df$type, levels = c("real", "sample swap", "cell shuffle"),
                  labels = c("real MO vs VLO", "null: MO/VLO swapped in half the mice", "null: nuclei labels shuffled within mouse"))
p <- ggplot(df, aes(n_DEG, cluster, colour = type, size = type)) +
  geom_point(data = subset(df, type != "real MO vs VLO"), position = position_jitter(height = 0.18, width = 0, seed = 1), alpha = 0.8) +
  geom_point(data = subset(df, type == "real MO vs VLO")) +
  scale_colour_manual(values = setNames(c("#F26B4F", "grey35", "#5B8DB8"), levels(df$type)), breaks = levels(df$type), name = NULL) +
  scale_size_manual(values = setNames(c(3.5, 1.8, 1.8), levels(df$type)), breaks = levels(df$type), name = NULL) +
  guides(colour = guide_legend(ncol = 1), size = guide_legend(ncol = 1)) +
  facet_grid(group ~ ., scales = "free_y", space = "free_y", switch = "y") +
  scale_x_continuous(limits = c(0, NA), expand = expansion(mult = c(0, 0.08))) +
  labs(title = "Real vs label-shuffled DEG counts (pseudobulk limma-voom)", x = "# of DEGs", y = NULL) +
  theme_minimal(base_size = 13) +
  theme(strip.placement = "outside", strip.text.y.left = element_text(angle = 90, size = 12),
        panel.grid.minor = element_blank(), panel.grid.major.y = element_blank(), panel.spacing = unit(1, "lines"),
        legend.position = "bottom", plot.title.position = "plot", plot.title = element_text(hjust = 0.5))
ggsave(file.path(out_dir, "real_vs_null_pseudobulk.pdf"), p, width = 6.5, height = 6)
ggsave(file.path(out_dir, "real_vs_null_pseudobulk.png"), p, width = 6.5, height = 6, dpi = 300)
message("Done. See ", normalizePath(out_dir))
