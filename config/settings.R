# =============================================================================
# config/settings.R  -  settings shared by every R script
# -----------------------------------------------------------------------------
# Not run directly: every script loads it through snrnaseq/R/helpers.R.
# Change a value here once and every analysis uses it, so all figures are made
# with the same data and the same DEG criteria.
#
# Machine-specific paths live in config/paths.yaml (copy paths.example.yaml).
# Values that only matter for one script are in that script's own EDIT block.
# =============================================================================

paths <- local({
  f <- here::here("config", "paths.yaml")
  if (!file.exists(f)) stop("config/paths.yaml not found - copy config/paths.example.yaml and edit it.")
  p <- yaml::read_yaml(f)
  lapply(p, function(x) if (grepl("^(/|~|[A-Za-z]:)", x)) path.expand(x) else here::here(x))
})

# ---- 1. Mouse Seurat objects --------------------------------------------------
# name = list(path to .rds, cluster column, names for the cluster numbers)
objects <- list(
  Excitatory = list(path = paths$mouse_excitatory,
                    cluster_col = "seurat_clusters",
                    # checked with marker DotPlot: 5 = L5 ET (Fezf2, Pou3f1), 6 = L5/6 NP (Tshz2)
                    names = c("0" = "L2/3 IT", "1" = "L4 IT", "4" = "L5 IT", "3" = "L6 IT",
                              "8" = "L6 IT Car12", "5" = "L5 ET", "6" = "L5/6 NP",
                              "2" = "L6 CT1", "7" = "L6 CT2")),
  Inhibitory = list(path = paths$mouse_inhibitory,
                    cluster_col = "seurat_clusters",
                    names = c("0" = "Pvalb", "1" = "Sst", "2" = "Vip", "3" = "Lamp5"))
)
whole_path <- paths$mouse_whole_ofc   # whole-OFC object (all cell types), 01_ambient_decontx.R only
mouse_col  <- "Mouse"            # metadata column: which animal
region_col <- "Brain_Structure"  # metadata column: MO / VLO (mOFC / vlOFC also accepted)

# ---- 2. Human data (written by 01_prepare_human_OFC.py and 02_prepare_allen_layers.py) ----
human_dir       <- paths$human_subset_dir
human_label_col <- "celltypes_final"   # Frohlich et al. paper labels (Exc_L2-3, Exc_L3-5 ...)
human_donor_col <- "Donor"
allen_dir       <- paths$allen_profiles_dir

# ---- 3. Where results go (one folder per analysis inside results_root) -----------
results_root <- file.path(paths$results_dir, "snrnaseq")
res_dir <- function(name) { d <- file.path(results_root, name); dir.create(d, recursive = TRUE, showWarnings = FALSE); d }
counts_file       <- file.path(results_root, "decontX/decontX_counts.rds")       # ambient-corrected counts (01_ambient_decontx.R)
ambient_gene_file <- file.path(results_root, "ambient/likely_ambient_genes.csv")  # likely-ambient genes (02_flag_ambient_genes.R)

# ---- 4. THE DEG RULE (used by every DE analysis) --------------------------------
# A gene is a DEG when ALL of these hold:
fdr_cutoff     <- 0.05   # BH-adjusted p-value (FDR) below this
lfc_cutoff     <- 1      # |log2 fold change| above this (= more than 2-fold)
min_pct_detect <- 0.25   # detected (>= 1 count) in at least this fraction of nuclei in at
                         # least ONE of the two groups compared (= min.pct 0.25 of the
                         # original FindMarkers analysis)
#                        # ... and the gene is not on the likely-ambient list (02_flag_ambient_genes.R)
min_nuclei_per_sample <- 10   # a pseudobulk sample (mouse x region, per cluster) needs this many nuclei

# ---- 5. THE DISPLAY RULE (which DEGs are labelled / shown in heatmaps / dot plots) ----
# DEGs whose AveExpr (mean log2-CPM across samples) is above the median of all
# tested genes, ranked by |log2FC| (largest first).
display_min_AveExpr <- "median"   # or a number, or -Inf to switch off

# ---- 6. Volcano plots -----------------------------------------------------------
volcano_hide_excluded <- TRUE   # TRUE: genes detected in < 25% of nuclei (both groups) and likely-ambient
                                # genes are left out of every volcano plot. FALSE: drawn in pink / light grey.

# ---- 7. Allen human layer profiles (04_human_L4_layer_mapping.R, 05_human_clusters_to_layers.R) ----
allen_split_sublayers  <- TRUE        # TRUE: areas dissected into sub-layers (e.g. V1C L4ab, L4c) keep them;
                                      # FALSE: sub-layers merged (L4ab + L4c -> L4) everywhere
allen_drop_layers      <- c("L1", "WM")   # L1: almost no excitatory neurons; WM: white matter
allen_exclude_areas    <- c("CgG")    # CgG has no L4
allen_require_layer    <- "L4"        # also drop any other area without an L4 profile (NULL = no check)
allen_min_layer_cells  <- 20          # profiles from fewer nuclei are not used
allen_n_genes          <- 500         # most layer-variable genes used per area
allen_min_profile_expr <- 1           # gene must reach log2(CPM+1) >= 1 in at least one layer of the area
allen_center_profiles  <- TRUE        # compare with how each layer DIFFERS from the mean of that area's layers
