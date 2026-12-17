# =============================================================================
# 02_flag_ambient_genes.R                               (preprocessing, run once)
# -----------------------------------------------------------------------------
# PURPOSE: a data-driven list of "likely ambient" genes - genes made mainly by
# NON-neuronal cells (oligodendrocytes, astrocytes, meninges ...). Even after
# DecontX, traces of them can differ between MO and VLO libraries, so these genes
# are kept in the tests but are NEVER counted, labelled or used as DEGs/markers
# (part of THE DEG RULE in config/settings.R).
#
# For every gene (whole-OFC DecontX counts):
#   1. level per cluster = CPM of the cluster's summed counts
#   2. clusters are called neuronal / non-neuronal from neuronal marker genes
#   3. flagged if  max non-neuronal CPM >= fold_cutoff x max neuronal CPM
#                  AND max non-neuronal CPM >= min_cpm
#
# INPUT : results/snrnaseq/decontX/ (01_ambient_decontx.R)
# OUTPUT: results/snrnaseq/ambient/likely_ambient_genes.csv   (ALL DE scripts use it)
#         results/snrnaseq/ambient/gene_specificity_all.csv
# =============================================================================

source(here::here("snrnaseq", "R", "helpers.R"))

# ---- EDIT THIS BLOCK --------------------------------------------------------
clusters_file <- file.path(results_root, "decontX/contamination_per_nucleus.csv")
neuron_markers <- c("Snap25", "Syt1", "Rbfox3", "Celf4")
neuron_clusters_manual <- NULL   # e.g. c("0","1","3") to set neuronal clusters by hand
fold_cutoff <- 10                # >= 10x higher in some non-neuronal type than in any neuronal type
min_cpm     <- 50                # and at least this abundant in that non-neuronal type
min_cluster_size <- 50           # ignore tiny clusters
out_dir <- res_dir("ambient")
# -----------------------------------------------------------------------------

# ==== BLOCK 1: cluster-level expression (CPM) =================================
counts <- readRDS(counts_file)
cl <- read.csv(clusters_file); cl <- cl[cl$cell %in% colnames(counts), ]
counts <- counts[, cl$cell]; cluster <- factor(as.character(cl$cluster))
sizes <- table(cluster); use <- cluster %in% names(sizes)[sizes >= min_cluster_size]
counts <- counts[, use]; cluster <- droplevels(cluster[use])
pb  <- make_pseudobulk(counts, cluster)
cpm <- t(t(pb) / colSums(pb)) * 1e6

# ==== BLOCK 2: which clusters are neuronal? (CHECK THE PRINTED TABLE) ===========
mk <- intersect(neuron_markers, rownames(cpm))
if (!is.null(neuron_clusters_manual)) {
  neuronal <- colnames(cpm) %in% neuron_clusters_manual
} else {
  if (!length(mk)) stop("None of the neuronal marker genes were found; set neuron_clusters_manual instead.")
  score <- log2(colMeans(cpm[mk, , drop = FALSE]) + 1)
  neuronal <- score > (min(score) + max(score)) / 2      # halfway between lowest and highest
}
print(data.frame(cluster = colnames(cpm), n_nuclei = as.integer(sizes[colnames(cpm)]),
                 neuron_marker_CPM = if (length(mk)) round(colMeans(cpm[mk, , drop = FALSE])) else NA,
                 type = ifelse(neuronal, "neuronal", "non-neuronal")), row.names = FALSE)
if (!any(neuronal) || all(neuronal)) stop("Could not split clusters into neuronal and non-neuronal.")

# ==== BLOCK 3: flag genes and save the list (THE OUTPUT) ========================
max_neu <- apply(cpm[, neuronal, drop = FALSE], 1, max)
max_non <- apply(cpm[, !neuronal, drop = FALSE], 1, max)
ratio   <- (max_non + 1) / (max_neu + 1)
res <- data.frame(gene = rownames(cpm), max_neuronal_CPM = round(max_neu, 1), max_nonneuronal_CPM = round(max_non, 1),
                  top_nonneuronal_cluster = colnames(cpm)[!neuronal][apply(cpm[, !neuronal, drop = FALSE], 1, which.max)],
                  fold_nonneuronal_vs_neuronal = round(ratio, 1),
                  likely_ambient = ratio >= fold_cutoff & max_non >= min_cpm)
res <- res[order(-res$likely_ambient, -res$fold_nonneuronal_vs_neuronal), ]
write.csv(res, file.path(out_dir, "gene_specificity_all.csv"), row.names = FALSE)
write.csv(res[res$likely_ambient, ], file.path(out_dir, "likely_ambient_genes.csv"), row.names = FALSE)
cat(sprintf("\n%d of %d genes flagged as likely ambient\n", sum(res$likely_ambient), nrow(res)))

# ==== BLOCK 4: sanity check (information only) ===================================
# Glial genes should be flagged; neuronal genes (Snap25, Rorb) and Malat1 should not.
check <- c("Ptgds", "Plp1", "Mbp", "Mobp", "St18", "Mag", "Slc1a2", "Apoe", "Gfap", "Snap25", "Rorb", "Pcp4", "Malat1")
print(res[res$gene %in% check, ], row.names = FALSE)
