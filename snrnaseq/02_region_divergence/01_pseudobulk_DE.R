# =============================================================================
# 01_pseudobulk_DE.R
# -----------------------------------------------------------------------------
# PURPOSE: MO vs VLO differential expression for every
# excitatory and inhibitory cluster with PSEUDOBULK + limma-voom, instead of
# Seurat's FindMarkers (Wilcoxon on individual nuclei).
#
# PSEUDOBULK: for one cluster (say L4 IT), the counts of all its nuclei from
# Mouse1-MO are summed into one column, Mouse1-VLO into another, etc. -> 8 "mini
# bulk samples" (4 mice x 2 regions). The mouse is then the unit of replication
# (n = 4 pairs), not the thousands of nuclei. The model is PAIRED: ~ mouse + region.
#
# DEGs follow THE DEG RULE (config/settings.R): FDR < 0.05, |log2FC| > 1, detected in
# >= 25% of nuclei in MO or VLO, not likely-ambient.
#
# INPUT : the objects in config/settings.R, results/snrnaseq/decontX, results/snrnaseq/ambient
# OUTPUT: results/snrnaseq/MO_vs_VLO_DE/
#           DE_<object>_<cluster>.csv   full table per cluster (used by 07, 14)
#           DEG_summary.csv             one row per cluster (used by 08, 09)
# RUN TIME: ~2-5 min.
# =============================================================================

source(here::here("snrnaseq", "R", "helpers.R"))

# ---- EDIT THIS BLOCK --------------------------------------------------------
out_dir <- res_dir("MO_vs_VLO_DE")
# (everything else - objects, DEG criteria - is in config/settings.R)
# -----------------------------------------------------------------------------
ambient <- read_ambient()
summary_rows <- list()

for (obj_name in names(objects)) {
  # ==== BLOCK 1: load one object (counts + metadata) ============================
  dat <- load_mouse(objects[[obj_name]]); counts <- dat$counts; md <- dat$md

  for (cl in levels(md$cluster)) {
    # ==== BLOCK 2: choose mice with enough nuclei in BOTH regions ==================
    # A mouse is used for this cluster only if it has >= 10 nuclei in MO AND in VLO.
    # Clusters with fewer than 3 usable mice are not tested.
    in_cl <- which(md$cluster == cl)
    mice  <- mice_with_both_regions(md$mouse[in_cl], md$region[in_cl])
    if (length(mice) < 3) {
      message(sprintf("  %-12s skipped (only %d mice with >= %d nuclei in both regions)", cl, length(mice), min_nuclei_per_sample))
      summary_rows[[length(summary_rows) + 1]] <- data.frame(object = obj_name, cluster = cl, n_nuclei = length(in_cl),
                                                             n_mice_used = length(mice), note = "too few nuclei per mouse")
      next
    }
    use <- in_cl[md$mouse[in_cl] %in% mice]

    # ==== BLOCK 3: pseudobulk + paired limma-voom ==================================
    pb  <- make_pseudobulk(counts[, use, drop = FALSE], md$sample[use])
    res <- run_limma_voom(pb, sub("__.*", "", colnames(pb)), sub(".*__", "", colnames(pb)))

    # ==== BLOCK 4: apply THE DEG RULE and save the table ===========================
    # pct_A = fraction of VLO nuclei with the gene (logFC > 0 side), pct_B = MO.
    res <- annotate_degs(res, counts, cells_A = use[md$region[use] == "VLO"],
                         cells_B = use[md$region[use] == "MO"], ambient = ambient)
    n <- count_degs(res)
    out <- res; names(out)[names(out) == "pct_A"] <- "pct_VLO"; names(out)[names(out) == "pct_B"] <- "pct_MO"
    write.csv(out, file.path(out_dir, paste0("DE_", obj_name, "_", gsub("[^A-Za-z0-9]+", "_", cl), ".csv")), row.names = FALSE)

    # ==== BLOCK 5: one summary row per cluster =====================================
    message(sprintf("  %-12s nuclei=%5d mice=%d tested=%5d | DEGs=%4d (MO %d, VLO %d) | removed: low detection %d, ambient %d",
                    cl, length(use), length(mice), nrow(res), n[["n_DEG"]], n[["n_DEG_down"]], n[["n_DEG_up"]],
                    n[["n_removed_low_detection"]], n[["n_removed_ambient"]]))
    summary_rows[[length(summary_rows) + 1]] <- data.frame(
      object = obj_name, cluster = cl, n_nuclei = length(in_cl), n_mice_used = length(mice), n_genes_tested = nrow(res),
      n_DEG = n[["n_DEG"]], n_DEG_MO = n[["n_DEG_down"]], n_DEG_VLO = n[["n_DEG_up"]],
      n_pass_FDR_and_FC = n[["n_pass_stats"]], n_removed_low_detection = n[["n_removed_low_detection"]],
      n_removed_ambient = n[["n_removed_ambient"]], n_FDR_only = n[["n_FDR_only"]], note = "")
  }
  rm(dat, counts, md); invisible(gc())
}

summary_df <- bind_rows(summary_rows)
write.csv(summary_df, file.path(out_dir, "DEG_summary.csv"), row.names = FALSE)
print(summary_df)
message("\nDone. See ", normalizePath(out_dir), "\n'n_DEG' is the DEG count used in every figure.")
