# =============================================================================
# 02_pooled_DE.R                       (Fig. S2G, Tables S3 / S4)
# -----------------------------------------------------------------------------
# PURPOSE: MO vs VLO for ALL inhibitory neurons together (Fig. S2G volcano,
# Table S3) and, for the same statement about excitatory neurons, ALL excitatory
# neurons together (Table S4) - with the same pseudobulk limma-voom test and
# THE DEG RULE (config/settings.R) as every other analysis.
#
#   - All nuclei of an object from one mouse x region sample are summed into one
#     pseudobulk column (8 columns), paired test ~ mouse + region.
#   - log2FC > 0 = higher in VLO (right side), as in Fig. 4D.
#
# NOTE: pooling cell types means a DEG can also come from a different MIX of cell
# types in MO and VLO (e.g. more Sst cells in one region), not only from genes
# changing inside cells. With adjust_for_cluster = TRUE, pseudobulk is made per
# cluster x sample and the cluster is added to the model (~ cluster + mouse + region),
# which removes that effect. The per-cluster results are in 01_pseudobulk_DE.R.
#
# INPUT : objects in config/settings.R, results/snrnaseq/decontX, results/snrnaseq/ambient
# OUTPUT: results/snrnaseq/pooled_MO_vs_VLO/
#   DE_pooled_<object>.csv                 full table (Tables S3 / S4)
#   FigS2G_volcano_pooled_<object>.pdf/.png
# RUN TIME: ~1-3 min.
# =============================================================================

source(here::here("snrnaseq", "R", "helpers.R"))

# ---- EDIT THIS BLOCK --------------------------------------------------------
run_objects <- c("Inhibitory", "Excitatory")   # Fig. S2G = Inhibitory
adjust_for_cluster <- FALSE   # TRUE: remove cell-type composition differences (see NOTE above)
n_label     <- 10             # if there are more DEGs than this, label the top n per side (display rule);
                              # otherwise every DEG is labelled
x_limit     <- 8
side_colors <- c(left = "#a6cee3", right = "#66b39a")   # MO side blue, VLO side green (as Fig. 4D)
out_dir <- res_dir("pooled_MO_vs_VLO")
# -----------------------------------------------------------------------------
ambient <- read_ambient()

for (obj_name in run_objects) {
  # ==== BLOCK 1: load one object; keep mice with enough nuclei in both regions ======
  dat <- load_mouse(objects[[obj_name]]); counts <- dat$counts; md <- dat$md; rm(dat)
  mice <- mice_with_both_regions(md$mouse, md$region)
  use  <- which(md$mouse %in% mice)
  message(sprintf("%s: %d nuclei from %d mice", obj_name, length(use), length(mice)))

  # ==== BLOCK 2: pseudobulk + paired limma-voom ======================================
  if (!adjust_for_cluster) {
    pb  <- make_pseudobulk(counts[, use, drop = FALSE], md$sample[use])
    res <- run_limma_voom(pb, sub("__.*", "", colnames(pb)), sub(".*__", "", colnames(pb)))
  } else {
    key <- paste(md$sample[use], md$cluster[use], sep = "@@")
    n <- table(key); keep <- use[key %in% names(n)[n >= min_nuclei_per_sample]]
    pb <- make_pseudobulk(counts[, keep, drop = FALSE], paste(md$sample[keep], md$cluster[keep], sep = "@@"))
    smp <- sub("@@.*", "", colnames(pb)); cl <- sub(".*@@", "", colnames(pb))
    region <- factor(sub(".*__", "", smp), levels = c("MO", "VLO")); mouse <- factor(sub("__.*", "", smp))
    dge <- DGEList(pb); dge <- calcNormFactors(dge[filterByExpr(dge, group = region), , keep.lib.sizes = FALSE])
    design <- model.matrix(~ factor(cl) + mouse + region)
    fit <- eBayes(lmFit(voom(dge, design), design))
    tt <- topTable(fit, coef = "regionVLO", number = Inf, sort.by = "P")
    res <- data.frame(gene = rownames(tt), tt[, c("logFC", "AveExpr", "t", "P.Value", "adj.P.Val")], row.names = NULL)
  }

  # ==== BLOCK 3: DEG rule, save table (Table S3 / S4) ================================
  res <- annotate_degs(res, counts, use[md$region[use] == "VLO"], use[md$region[use] == "MO"], ambient)
  n <- count_degs(res)
  out <- res; names(out)[names(out) == "pct_A"] <- "pct_VLO"; names(out)[names(out) == "pct_B"] <- "pct_MO"
  write.csv(out, file.path(out_dir, paste0("DE_pooled_", obj_name, ".csv")), row.names = FALSE)
  message(sprintf("  DEGs: %d (MO %d, VLO %d) | removed: low detection %d, ambient %d",
                  n[["n_DEG"]], n[["n_DEG_down"]], n[["n_DEG_up"]], n[["n_removed_low_detection"]], n[["n_removed_ambient"]]))
  if (n[["n_DEG"]]) print(res[res$is_DEG, c("gene", "logFC", "adj.P.Val", "pct_A", "pct_B")], row.names = FALSE)

  # ==== BLOCK 4: volcano plot (Fig. S2G) =============================================
  lab <- if (n[["n_DEG"]] <= n_label) res$gene[res$is_DEG] else c(pick_display(res, n_label, -1), pick_display(res, n_label, +1))
  p <- plot_volcano(res, lab, "MO", "VLO", x_limit = x_limit, side_colors = side_colors,
                    title = sprintf("%s neurons  (MO %d | VLO %d DEGs)", obj_name, n[["n_DEG_down"]], n[["n_DEG_up"]]))
  ggsave(file.path(out_dir, paste0("FigS2G_volcano_pooled_", obj_name, ".pdf")), p, width = 7, height = 5.2)
  ggsave(file.path(out_dir, paste0("FigS2G_volcano_pooled_", obj_name, ".png")), p, width = 7, height = 5.2, dpi = 300)
  rm(counts, md); invisible(gc())
}
message("\nDone. See ", normalizePath(out_dir))
