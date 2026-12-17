# =============================================================================
# 04_bootstrap_downsampling.R          (cluster-size control 2: equal-size draws)
# -----------------------------------------------------------------------------
# PURPOSE: make every cluster the SAME size, redo the MO vs VLO test, and repeat
# with many random draws. If a cluster still has more DEGs than another when
# both have the same number of nuclei, the difference is not a cluster-size effect.
#
# Each iteration, for every cluster:
#   - draw n_per_sample nuclei at random from EACH mouse x region sample
#   - pseudobulk + paired limma-voom (as 01_pseudobulk_DE.R)
#   - count DEGs with THE DEG RULE (detection is computed on the drawn nuclei)
#
# INPUT : objects in config/settings.R, results/snrnaseq/decontX, results/snrnaseq/ambient
# OUTPUT: results/snrnaseq/bootstrap/
#   bootstrap_all_iterations.csv   n_DEG for every cluster x iteration (used by 11)
#   bootstrap_summary.csv          mean and 95% interval per cluster
#   bootstrap_gene_frequency.csv   how often each gene was a DEG (robustness)
# RUN TIME: ~10-30 min for 100 iterations.
# =============================================================================

source(here::here("snrnaseq", "R", "helpers.R"))

# ---- EDIT THIS BLOCK --------------------------------------------------------
n_per_sample <- 50     # nuclei drawn per mouse x region sample per cluster. 50 keeps
                       # all clusters except L6 CT2 and Car12 (too few MO nuclei)
n_iterations <- 100
seed    <- 1
out_dir <- res_dir("bootstrap")
# -----------------------------------------------------------------------------
set.seed(seed)
ambient <- read_ambient()
all_iter <- list(); gene_freq <- list()

for (obj_name in names(objects)) {
  # ==== BLOCK 1: load one object =============================================
  dat <- load_mouse(objects[[obj_name]]); counts <- dat$counts; md <- dat$md

  for (cl in levels(md$cluster)) {
    # ==== BLOCK 2: mice with >= n_per_sample nuclei in both regions ==============
    in_cl <- which(md$cluster == cl)
    mice  <- mice_with_both_regions(md$mouse[in_cl], md$region[in_cl], min_n = n_per_sample)
    if (length(mice) < 3) { message(sprintf("  %-12s skipped (fewer than 3 mice with >= %d nuclei in both regions)", cl, n_per_sample)); next }
    samples_use <- as.vector(outer(mice, c("MO", "VLO"), paste, sep = "__"))
    idx_by_sample <- lapply(samples_use, function(s) in_cl[md$sample[in_cl] == s])

    # ==== BLOCK 3: the iterations =============================================
    nDEG <- integer(n_iterations); hits <- character(0)
    for (b in seq_len(n_iterations)) {
      pick <- unlist(lapply(idx_by_sample, function(ix) ix[sample.int(length(ix), n_per_sample)]))
      pb   <- make_pseudobulk(counts[, pick, drop = FALSE], md$sample[pick])
      res  <- run_limma_voom(pb, sub("__.*", "", colnames(pb)), sub(".*__", "", colnames(pb)))
      res  <- annotate_degs(res, counts, pick[md$region[pick] == "VLO"], pick[md$region[pick] == "MO"], ambient)
      nDEG[b] <- sum(res$is_DEG); hits <- c(hits, res$gene[res$is_DEG])
    }
    message(sprintf("  %-12s mice=%d  mean DEGs=%.1f  (95%% interval %g-%g)", cl, length(mice), mean(nDEG),
                    quantile(nDEG, 0.025), quantile(nDEG, 0.975)))
    all_iter[[length(all_iter) + 1]] <- data.frame(object = obj_name, cluster = cl, n_mice = length(mice),
                                                   iteration = seq_len(n_iterations), n_DEG = nDEG)
    if (length(hits)) { tf <- table(hits)
      gene_freq[[length(gene_freq) + 1]] <- data.frame(object = obj_name, cluster = cl, gene = names(tf),
                                                       fraction_of_iterations = as.numeric(tf) / n_iterations) }
  }
  rm(dat, counts, md); invisible(gc())
}

# ==== BLOCK 4: save results ====================================================
iter_df <- bind_rows(all_iter)
write.csv(iter_df, file.path(out_dir, "bootstrap_all_iterations.csv"), row.names = FALSE)
summ <- iter_df %>% group_by(object, cluster, n_mice) %>%
  summarise(mean_nDEG = mean(n_DEG), sd_nDEG = sd(n_DEG), lower95 = quantile(n_DEG, 0.025),
            upper95 = quantile(n_DEG, 0.975), .groups = "drop") %>% arrange(desc(mean_nDEG))
write.csv(summ, file.path(out_dir, "bootstrap_summary.csv"), row.names = FALSE)
print(as.data.frame(summ))
if (length(gene_freq)) write.csv(bind_rows(gene_freq) %>% arrange(object, cluster, desc(fraction_of_iterations)),
                                 file.path(out_dir, "bootstrap_gene_frequency.csv"), row.names = FALSE)
writeLines(as.character(n_per_sample), file.path(out_dir, "n_per_sample.txt"))   # read by bootstrap_plot.R for its subtitle
message("Done. See ", normalizePath(out_dir))
