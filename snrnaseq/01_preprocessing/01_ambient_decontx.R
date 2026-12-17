# =============================================================================
# 01_ambient_decontx.R                                  (preprocessing, run once)
# -----------------------------------------------------------------------------
# PURPOSE: estimate and remove ambient (free-floating) RNA from every nucleus with DecontX.
#
# Oligodendrocyte genes (Plp1, Ptgds, Mbp ...) showed up as DEGs inside NEURONS.
# Neurons don't make these RNAs, so they are contamination from the liquid during
# nuclei isolation. DecontX models each nucleus as (its own cell type's profile)
# + (contamination from other cell types) and removes the contamination part.
# It needs the WHOLE-OFC object (all cell types) to learn what contamination looks
# like, and is run per sample (each 10x library has its own ambient "soup").
#
# INPUT : whole-OFC object (whole_path in config/settings.R)
# OUTPUT: results/snrnaseq/decontX/decontX_counts.rds          corrected counts, ALL later scripts use it
#         results/snrnaseq/decontX/contamination_per_nucleus.csv  (02_flag_ambient_genes.R uses it)
#         results/snrnaseq/decontX/contamination_summary.pdf
# RUN TIME: 15-60 min.
# ONE-TIME SETUP: BiocManager::install("celda")
# =============================================================================

source(here::here("snrnaseq", "R", "helpers.R"))
suppressPackageStartupMessages(library(celda))

# ---- EDIT THIS BLOCK --------------------------------------------------------
cluster_col <- "seurat_clusters"   # broad clusters of the whole object (neurons, oligos, astros...)
sample_col  <- "orig.ident"        # the 8 libraries (one per mouse x region)
min_genes <- 400; max_mt <- 5; max_umi <- 30000   # same QC thresholds as the Methods
out_dir <- res_dir("decontX")
# -----------------------------------------------------------------------------
set.seed(1)

# ==== BLOCK 1: load whole object and apply QC ==================================
# Reads raw counts + metadata and keeps nuclei passing the Methods' QC, so
# DecontX learns from good-quality nuclei.
obj <- readRDS(whole_path)
counts <- get_counts(obj, "RNA"); md <- obj@meta.data; rm(obj); invisible(gc())
keep <- md$nFeature_RNA >= min_genes & md$percent.mt < max_mt & md$nCount_RNA <= max_umi
message(sprintf("Nuclei passing QC: %d of %d", sum(keep), length(keep)))
counts <- counts[, keep]; md <- md[keep, ]
z <- as.character(md[[cluster_col]]); batch <- as.character(md[[sample_col]])

# ==== BLOCK 2: run DecontX and save corrected counts (THE OUTPUT) ===============
# One model per sample. Corrected counts are rounded to whole numbers (needed
# for pseudobulk) and saved. Every later mouse analysis reads this file.
res <- decontX(x = counts, z = z, batch = batch, verbose = TRUE)
clean <- res$decontXcounts; clean@x <- round(clean@x); clean <- Matrix::drop0(clean)
saveRDS(clean, file.path(out_dir, "decontX_counts.rds"))

# ==== BLOCK 3: contamination per nucleus (needed by 02_flag_ambient_genes.R) ==================
cont <- data.frame(cell = colnames(counts), sample = batch, cluster = z, contamination = res$contamination)
if (region_col %in% colnames(md)) cont$region <- standardize_region(md[[region_col]])
if (mouse_col %in% colnames(md))  cont$mouse  <- md[[mouse_col]]
write.csv(cont, file.path(out_dir, "contamination_per_nucleus.csv"), row.names = FALSE)

# ==== BLOCK 4: summaries (information only - can be deleted) ====================
# Boxplots of the contamination fraction per sample and per cluster, and how much
# the oligodendrocyte genes dropped inside neurons.
print(cont %>% group_by(sample) %>% summarise(median = round(median(contamination), 3), n = n()))
pdf(file.path(out_dir, "contamination_summary.pdf"), width = 8, height = 5)
print(ggplot(cont, aes(sample, contamination)) + geom_boxplot(outlier.size = 0.2) + theme_classic() +
        labs(title = "Estimated ambient RNA fraction per nucleus, by sample") +
        theme(axis.text.x = element_text(angle = 45, hjust = 1)))
print(ggplot(cont, aes(cluster, contamination)) + geom_boxplot(outlier.size = 0.2) + theme_classic() +
        labs(title = "Estimated ambient RNA fraction, by cluster"))
dev.off()
olig <- intersect(c("Plp1", "Mbp", "Ptgds", "Mobp", "St18"), rownames(counts))
if (length(olig) && "Snap25" %in% rownames(counts)) {
  snap <- tapply(counts["Snap25", ], z, mean); neur <- z %in% names(snap)[snap > 2 * median(snap)]
  before <- Matrix::rowSums(counts[olig, neur, drop = FALSE]) / sum(counts[, neur])
  after  <- Matrix::rowSums(clean[olig, neur, drop = FALSE]) / sum(clean[, neur])
  cat("\nOligodendrocyte genes in NEURONS, per 10,000 counts, before -> after:\n")
  print(round(data.frame(before = before * 1e4, after = after * 1e4, row.names = olig), 2))
}
message("Done. See ", normalizePath(out_dir))
