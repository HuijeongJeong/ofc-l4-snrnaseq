# =============================================================================
# fig4DE_volcano_heatmap.R                                  (Fig. 4D and 4E)
# -----------------------------------------------------------------------------
# PURPOSE: remake Fig. 4D (volcano plots) and Fig. 4E (heatmap of representative
# MO / VLO markers) from the pseudobulk results of 01_pseudobulk_DE.R.
#   - Volcano plots: 8 excitatory clusters and the 4 interneuron types.
#   - Heatmap: the four most divergent clusters at equal cluster size
#     (04_bootstrap_downsampling.R bootstrap): L2/3 IT, L4 IT, L5 IT, L5 ET.
#
#   - x axis = log2FC VLO vs MO (positive = higher in VLO, as in the original,
#     so MO-enriched genes are on the left). y axis = -log10(FDR).
#   - Colours (same in every volcano of the paper): red = DEG (THE DEG RULE),
#     blue = FDR < 0.05 only, dark grey = NS, pink = passes FDR and fold change but
#     detected in < 25% of nuclei (excluded), light grey = likely ambient (excluded).
#   - Labelled genes and heatmap genes follow THE DISPLAY RULE: DEGs with AveExpr
#     above the median, largest |log2FC| first (or your own list, manual_genes).
#   - Fig. 4E in two versions:
#       4E_pseudobulk: one column per mouse x region sample (matches the statistics)
#       4E_cells     : single nuclei pooled across mice, equal numbers of MO and VLO
#                      nuclei per cluster - same layout as the original Fig. 4E
#
# INPUT : results/snrnaseq/MO_vs_VLO_DE/DE_*.csv (01_pseudobulk_DE.R); excitatory object + DecontX counts
# OUTPUT: results/snrnaseq/fig4DE/
# RUN TIME: ~2-5 min.
# =============================================================================

source(here::here("snrnaseq", "R", "helpers.R"))
suppressPackageStartupMessages(library(patchwork))

# ---- EDIT THIS BLOCK --------------------------------------------------------
de_dir <- file.path(results_root, "MO_vs_VLO_DE")
out_dir <- res_dir("fig4DE")
# Volcano plots (Fig. 4D): which clusters, per object
volcano_sets <- list(
  Excitatory = c("L2/3 IT", "L4 IT", "L5 IT", "L5 ET", "L5/6 NP", "L6 IT", "L6 CT1", "L6 CT2"),
  Inhibitory = c("Pvalb", "Sst", "Vip", "Lamp5"))
volcano_ncol <- 4               # panels per row in the combined figures
n_label      <- 8               # genes labelled per side (display rule)
x_limit      <- 8               # x axis -8..+8; genes beyond are drawn as triangles at the edge
side_colors  <- c(left = "#a6cee3", right = "#66b39a")   # shading of |log2FC| > 1: MO side blue, VLO side green
# Heatmap (Fig. 4E)
top_clusters <- c("L2/3 IT", "L4 IT", "L5 IT", "L5 ET")
n_heat       <- 4               # genes per side (MO, VLO) per cluster -> 8 per cluster
manual_genes <- NULL            # or e.g. list(`L4 IT` = c("GeneA", "GeneB"), `L5 ET` = c(...))
cells_per_region_max <- 1000    # nuclei per region per cluster in 4E_cells
heat_colors    <- c("#b55ab5", "#140814", "#d8d055")   # Seurat purple-black-yellow, toned down
region_colors  <- c(MO = "#a6cee3", VLO = "#66b39a")
cluster_colors <- c(`L2/3 IT` = "#f06a5d", `L4 IT` = "#d4962b", `L5 IT` = "#8fa33c", `L5 ET` = "#14b4de")
# -----------------------------------------------------------------------------
safe <- function(x) gsub("[^A-Za-z0-9]+", "_", x)

# ==== BLOCK 1: read the DE tables of 01_pseudobulk_DE.R =================================
read_de <- function(obj_name, cl) {
  f <- file.path(de_dir, paste0("DE_", obj_name, "_", safe(cl), ".csv"))
  if (!file.exists(f)) { message("  no DE table for ", cl, " (", f, ") - skipped"); return(NULL) }
  d <- read.csv(f); d$cluster <- cl
  d$category <- factor(d$category, levels = names(volcano_colors)); d
}

# ==== BLOCK 2: Fig. 4D volcano plots ===========================================
# One PDF page per cluster (..._each_cluster.pdf) + all clusters of an object in
# one figure (.pdf/.png) + DEG numbers per side (_nDEG.csv).
for (set in names(volcano_sets)) {
  de_v <- Filter(Negate(is.null), lapply(volcano_sets[[set]], function(cl) read_de(set, cl)))
  if (!length(de_v)) next
  title_of <- function(cl) if (set == "Inhibitory") toupper(cl) else cl
  make_one <- function(d, with_n) {
    lab <- c(pick_display(d, n_label, -1), pick_display(d, n_label, +1))
    ttl <- if (with_n) sprintf("%s  (MO %d | VLO %d DEGs)", title_of(d$cluster[1]), sum(d$is_DEG & d$logFC < 0),
                               sum(d$is_DEG & d$logFC > 0)) else title_of(d$cluster[1])
    plot_volcano(d, lab, "MO", "VLO", ttl, x_limit = x_limit, side_colors = side_colors)
  }
  pdf(file.path(out_dir, paste0("Fig4D_volcano_", set, "_each_cluster.pdf")), width = 7, height = 4.8)
  for (d in de_v) print(make_one(d, TRUE))
  dev.off()
  ncol <- min(volcano_ncol, length(de_v)); nrow <- ceiling(length(de_v) / ncol)
  pV <- wrap_plots(lapply(de_v, make_one, with_n = FALSE), ncol = ncol, guides = "collect") & theme(legend.position = "top")
  ggsave(file.path(out_dir, paste0("Fig4D_volcano_", set, ".pdf")), pV, width = 5.5 * ncol, height = 4.2 * nrow + 0.8)
  ggsave(file.path(out_dir, paste0("Fig4D_volcano_", set, ".png")), pV, width = 5.5 * ncol, height = 4.2 * nrow + 0.8, dpi = 300)
  nDEG <- bind_rows(lapply(de_v, function(d) data.frame(cluster = d$cluster[1], MO = sum(d$is_DEG & d$logFC < 0),
                                                       VLO = sum(d$is_DEG & d$logFC > 0))))
  write.csv(nDEG, file.path(out_dir, paste0("Fig4D_volcano_", set, "_nDEG.csv")), row.names = FALSE)
}

# ==== BLOCK 3: choose the heatmap genes (display rule or manual_genes) ==========
de <- setNames(lapply(top_clusters, function(cl) read_de("Excitatory", cl)), top_clusters)
heat_genes <- lapply(top_clusters, function(cl) {
  d <- de[[cl]]
  if (!is.null(manual_genes[[cl]])) { g <- manual_genes[[cl]]; lf <- d$logFC[match(g, d$gene)]
    return(list(MO = g[!is.na(lf) & lf < 0], VLO = g[!is.na(lf) & lf >= 0])) }
  list(MO = pick_display(d, n_heat, -1), VLO = pick_display(d, n_heat, +1))
}); names(heat_genes) <- top_clusters
sel <- bind_rows(lapply(top_clusters, function(cl) {
  g <- c(heat_genes[[cl]]$MO, heat_genes[[cl]]$VLO)
  cbind(cluster = cl, enriched_in = rep(c("MO", "VLO"), c(length(heat_genes[[cl]]$MO), length(heat_genes[[cl]]$VLO))),
        de[[cl]][match(g, de[[cl]]$gene), c("gene", "logFC", "AveExpr", "adj.P.Val", "pct_MO", "pct_VLO")])
}))
write.csv(sel, file.path(out_dir, "Fig4E_heatmap_genes.csv"), row.names = FALSE)
print(sel, row.names = FALSE)
gene_levels <- unlist(lapply(top_clusters, function(cl) rev(paste(cl, c(heat_genes[[cl]]$MO, heat_genes[[cl]]$VLO), sep = "::"))))

# ==== BLOCK 4: load the excitatory nuclei (for the heatmaps) ======================
dat <- load_mouse(objects$Excitatory); counts <- dat$counts; md <- dat$md; rm(dat)

# ==== BLOCK 5: Fig. 4E pseudobulk heatmap (one column per mouse x region) =========
# Colour = logCPM of each gene z-scored across the 8 samples. Shows that every
# mouse agrees. Output: Fig4E_heatmap_pseudobulk.pdf/.png
hm <- bind_rows(lapply(top_clusters, function(cl) {
  genes <- c(heat_genes[[cl]]$MO, heat_genes[[cl]]$VLO); if (!length(genes)) return(NULL)
  idx <- which(md$cluster == cl); n <- table(md$sample[idx])
  idx <- idx[md$sample[idx] %in% names(n)[n >= min_nuclei_per_sample]]
  dge <- calcNormFactors(DGEList(make_pseudobulk(counts[, idx, drop = FALSE], md$sample[idx])))
  z <- t(scale(t(cpm(dge, log = TRUE, prior.count = 2)[genes, , drop = FALSE])))
  df <- as.data.frame(as.table(z)); colnames(df) <- c("gene", "sample", "z")
  df$region <- sub(".*__", "", df$sample); df$mouse <- sub("__.*", "", df$sample); df$cluster <- cl; df
}))
hm$cluster <- factor(hm$cluster, levels = top_clusters); hm$region <- factor(hm$region, levels = c("MO", "VLO"))
hm$col_lab <- paste(hm$region, hm$mouse); hm$col_lab <- factor(hm$col_lab, levels = unique(hm$col_lab[order(hm$region, hm$mouse)]))
hm$gene_id <- factor(paste(hm$cluster, hm$gene, sep = "::"), levels = gene_levels)
hm$z <- pmax(pmin(hm$z, 2.5), -2.5)
p4E <- ggplot(hm, aes(col_lab, gene_id, fill = z)) + geom_tile(colour = "white", linewidth = 0.3) +
  facet_grid(cluster ~ region, scales = "free", space = "free", switch = "y") +
  scale_y_discrete(labels = function(x) sub(".*::", "", x), position = "right") +
  scale_fill_gradientn(colours = heat_colors, limits = c(-2.5, 2.5), name = "Scaled\nexpression\n(z-score)") +
  labs(x = NULL, y = NULL, title = "Representative MO and VLO markers\n(pseudobulk, one column per mouse)") +
  theme_minimal(base_size = 11) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), panel.grid = element_blank(), strip.placement = "outside",
        strip.text.y.left = element_text(angle = 0, face = "bold"), strip.text.x = element_text(face = "bold"),
        plot.title.position = "plot", plot.title = element_text(hjust = 0.5, size = 11))
ggsave(file.path(out_dir, "Fig4E_heatmap_pseudobulk.pdf"), p4E, width = 6, height = 1.2 + 0.22 * length(gene_levels))
ggsave(file.path(out_dir, "Fig4E_heatmap_pseudobulk.png"), p4E, width = 6, height = 1.2 + 0.22 * length(gene_levels), dpi = 300)

# ==== BLOCK 6: Fig. 4E single-nucleus heatmap (layout of the original figure) ======
# Nuclei pooled across mice, equal numbers of MO and VLO nuclei per cluster,
# expression scaled per gene across the nuclei shown (as Seurat's DoHeatmap,
# clipped at +-2.5). Output: Fig4E_heatmap_cells.pdf/.png
set.seed(1)
hc <- bind_rows(lapply(top_clusters, function(cl) {
  genes <- c(heat_genes[[cl]]$MO, heat_genes[[cl]]$VLO); if (!length(genes)) return(NULL)
  idx <- which(md$cluster == cl); reg <- md$region[idx]
  n_each <- min(c(table(reg)[c("MO", "VLO")], cells_per_region_max))
  pick <- unlist(lapply(c("MO", "VLO"), function(r) { i <- idx[reg == r]; i[sample.int(length(i), n_each)] }))
  so <- NormalizeData(CreateSeuratObject(counts[, pick, drop = FALSE], min.cells = 0, min.features = 0), verbose = FALSE)
  so <- ScaleData(so, features = genes, verbose = FALSE)
  z  <- pmax(pmin(as.matrix(get_data(so, "scale.data"))[genes, , drop = FALSE], 2.5), -2.5)
  region <- md$region[pick]
  pos <- ave(seq_along(pick), region, FUN = function(v) (seq_along(v) - 0.5) / length(v))
  message(sprintf("  %s: %d MO + %d VLO nuclei in the heatmap", cl, n_each, n_each))
  data.frame(cluster = cl, gene = rep(genes, times = ncol(z)), region = rep(region, each = length(genes)),
             x = rep(pos, each = length(genes)), w = 1 / n_each, z = as.vector(z))
}))
hc$cluster <- factor(hc$cluster, levels = top_clusters); hc$region <- factor(hc$region, levels = c("MO", "VLO"))
hc$gene_id <- factor(paste(hc$cluster, hc$gene, sep = "::"), levels = gene_levels)
panel_theme <- theme_void(base_size = 11) + theme(panel.spacing = unit(4, "pt"), strip.text = element_blank())
p_heat <- ggplot(hc, aes(x, gene_id, fill = z)) + geom_tile(aes(width = w), height = 1) +
  facet_grid(cluster ~ region, scales = "free_y", space = "free_y") +
  scale_y_discrete(labels = function(x) sub(".*::", "", x)) + scale_x_continuous(expand = c(0, 0)) +
  scale_fill_gradientn(colours = heat_colors, limits = c(-2.5, 2.5), name = "Scaled\nexpression\n(z-score)") +
  panel_theme + theme(axis.text.y = element_text(size = 10, hjust = 1, margin = margin(r = 3)))
p_top <- ggplot(data.frame(region = factor(c("MO", "VLO"), levels = c("MO", "VLO"))), aes(0.5, 1, fill = region)) +
  geom_tile(width = 1, height = 1) + geom_text(aes(label = region), size = 4.5) + facet_grid(~ region) +
  scale_fill_manual(values = region_colors, guide = "none") + scale_x_continuous(expand = c(0, 0)) + panel_theme
lab_df <- data.frame(cluster = factor(top_clusters, levels = top_clusters),
                     n = vapply(top_clusters, function(cl) length(c(heat_genes[[cl]]$MO, heat_genes[[cl]]$VLO)), 1L))
lab_df <- lab_df[lab_df$n > 0, ]
p_lab <- ggplot(lab_df) + geom_rect(aes(xmin = 0, xmax = 1, ymin = 0.5, ymax = n + 0.5, fill = cluster)) +
  geom_text(aes(x = 0.5, y = (n + 1) / 2, label = cluster), angle = -90, size = 4.2) +
  facet_grid(cluster ~ ., scales = "free_y", space = "free_y") + scale_fill_manual(values = cluster_colors, guide = "none") +
  scale_y_continuous(expand = c(0, 0)) + scale_x_continuous(expand = c(0, 0)) + panel_theme
p4Ec <- (p_top + plot_spacer() + p_heat + p_lab) +
  plot_layout(ncol = 2, widths = c(10, 0.7), heights = c(1.3, length(gene_levels)), guides = "collect")
ggsave(file.path(out_dir, "Fig4E_heatmap_cells.pdf"), p4Ec, width = 7, height = 1 + 0.27 * length(gene_levels))
ggsave(file.path(out_dir, "Fig4E_heatmap_cells.png"), p4Ec, width = 7, height = 1 + 0.27 * length(gene_levels), dpi = 300)
message("Done. See ", normalizePath(out_dir))
