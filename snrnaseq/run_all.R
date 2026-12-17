# =============================================================================
# run_all.R  -  the whole snRNA-seq analysis in dependency order
# -----------------------------------------------------------------------------
# Run from anywhere inside the repository:  Rscript snrnaseq/run_all.R
# The two Python data-preparation scripts (04_cross_species/01_*.py and 02_*.py)
# must have been run once before the cross-species step.
# Each script can also be run on its own once its inputs exist.
# =============================================================================

steps <- c(
  # 1. preprocessing: ambient RNA
  "01_preprocessing/01_ambient_decontx.R",          # DecontX on the whole-OFC object (slow)
  "01_preprocessing/02_flag_ambient_genes.R",       # likely-ambient gene list (part of the DEG rule)
  # 2. MO vs VLO divergence per cluster
  "02_region_divergence/01_pseudobulk_DE.R",        # pseudobulk limma-voom, every cluster
  "02_region_divergence/02_pooled_DE.R",            # all inhibitory / all excitatory neurons pooled
  "02_region_divergence/03_DEGs_vs_cluster_size.R", # size control 1: regression residuals
  "02_region_divergence/04_bootstrap_downsampling.R", # size control 2: equal-size draws (slow)
  "02_region_divergence/05_null_models.R",          # false-positive check: label swaps / shuffles
  # 3. identity of the L4 IT cluster
  "03_L4IT_identity/01_L4IT_DE.R",
  "03_L4IT_identity/02_GO_enrichment.R",
  # 4. mouse vs human
  "04_cross_species/03_mouse_vs_human.R",
  "04_cross_species/04_human_L4_layer_mapping.R",
  "04_cross_species/05_human_clusters_to_layers.R",
  # figures drawn from the saved results
  "figures/fig4C_lollipop.R",
  "figures/fig4DE_volcano_heatmap.R",
  "figures/bootstrap_plot.R"
)

for (s in steps) {
  message("\n==== ", s, " ====")
  t0 <- Sys.time()
  local(source(here::here("snrnaseq", s), local = TRUE))
  message(sprintf("==== %s done in %.1f min", s, as.numeric(difftime(Sys.time(), t0, units = "mins"))))
}
