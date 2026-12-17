# =============================================================================
# 03_mouse_vs_human.R                         (mouse vs human OFC clusters)
# -----------------------------------------------------------------------------
# PURPOSE: compare the mouse OFC excitatory clusters with human OFC (BA11)
# excitatory neurons from Frohlich et al. 2024 (paper labels, celltypes_final),
# and ask whether mouse "L4 IT" matches the human RORB+ layer-4 neurons.
#   A. Layer markers, both directions (dot plots)
#      A1. Frohlich et al. Ext. Data Fig. 3c markers -> mouse clusters
#      A2. our mouse markers (Otof, Rorb, Etv1 + L4 IT vs L5 IT / L2/3 IT DEGs
#          from 01_L4IT_DE.R, display rule) -> human clusters
#   D. Label transfer, both directions (Seurat anchors, CCA)
#      D1. mouse reference -> human query: which mouse label does each human cluster get?
#      D2. human reference -> mouse query: which human label does each mouse cluster get?
#
# INPUT : excitatory object + DecontX counts; results/snrnaseq/L4IT_DE (01_L4IT_DE.R);
#         human subset (01_prepare_human_OFC.py)
# OUTPUT: results/snrnaseq/cross_species/
# RUN TIME: ~10-30 min (label transfer is the slow part).
# =============================================================================

source(here::here("snrnaseq", "R", "helpers.R"))

# ---- EDIT THIS BLOCK --------------------------------------------------------
out_dir <- res_dir("cross_species")
l4_de_files <- c(`L5 IT`   = file.path(results_root, "L4IT_DE/DE_L4IT_vs_L5IT.csv"),     # A2: mouse DEG sets (01_L4IT_DE.R)
                 `L2/3 IT` = file.path(results_root, "L4IT_DE/DE_L4IT_vs_L23IT.csv"))
n_dot_genes       <- 10     # top DEGs per direction shown in the A2 dot plot (display rule)
n_signature_genes <- 50     # max genes per set listed in A2_mouse_layer_DEG_sets_human_symbols.txt
max_ref_cells_per_label <- 2000   # D2: human reference capped per cluster so big clusters don't out-vote small ones
mouse_layer_order <- c("L2/3 IT", "L4 IT", "L5 IT", "L5 ET", "L5/6 NP", "L6 IT", "L6 IT Car12", "L6 CT1", "L6 CT2")
# -----------------------------------------------------------------------------
set.seed(1)

# ==== BLOCK 1: mouse data -> human gene names ===================================
# Mouse counts (DecontX, mt- removed) are renamed to their 1:1 human orthologs.
dat <- load_mouse(objects$Excitatory)
orth <- mouse_to_human(rownames(dat$counts))
message(nrow(orth), " one-to-one mouse-human orthologs")
m_counts <- dat$counts[orth$mouse, ]; rownames(m_counts) <- orth$human
m_label  <- as.character(dat$md$cluster); rm(dat); invisible(gc())

# ==== BLOCK 2: human data; Seurat objects with the shared genes ==================
hum <- load_human()
shared <- intersect(rownames(m_counts), rownames(hum$counts))
message(length(shared), " genes shared between species")
mo <- CreateSeuratObject(m_counts[shared, ], meta.data = data.frame(row.names = colnames(m_counts), label = m_label))
hu <- CreateSeuratObject(hum$counts[shared, ], meta.data = data.frame(row.names = colnames(hum$counts),
                         label = hum$meta[[human_label_col]], donor = hum$meta[[human_donor_col]]))
h_raw <- hum$raw; rm(m_counts, hum); invisible(gc())
mo <- NormalizeData(mo, verbose = FALSE)
if (h_raw) hu <- NormalizeData(hu, verbose = FALSE) else hu <- set_data(hu, get_data(hu, "counts"))   # already normalised
mo <- FindVariableFeatures(mo, nfeatures = 2000, verbose = FALSE)
hu <- FindVariableFeatures(hu, nfeatures = 2000, verbose = FALSE)
hvg <- union(VariableFeatures(mo), VariableFeatures(hu))
message(length(hvg), " variable genes used for label transfer")

# ==== BLOCK 3: order clusters by layer (L2/3 at the top ... L6 at the bottom) =====
layer_sort <- function(x) {      # human labels: by the layer range in the name, e.g. Exc_L2-3 < Exc_L3-5 < Exc_L4-6_1
  x <- unique(as.character(x[!is.na(x)]))
  m <- regmatches(x, regexec("L([0-9])(?:[-/]?L?([0-9]))?", x, perl = TRUE))
  first <- vapply(m, function(v) if (length(v)) as.numeric(v[2]) else Inf, 1)
  last  <- vapply(m, function(v) if (length(v) && nzchar(v[3])) as.numeric(v[3]) else if (length(v)) as.numeric(v[2]) else Inf, 1)
  x[order(first, last, x)]
}
mouse_order <- c(intersect(mouse_layer_order, unique(mo$label)), layer_sort(setdiff(unique(mo$label), mouse_layer_order)))
mo$label <- factor(mo$label, levels = mouse_order); hu$label <- factor(hu$label, levels = layer_sort(hu$label))
Idents(mo) <- "label"; Idents(hu) <- "label"
top_down <- scale_y_discrete(limits = rev)
keep_shared <- function(sets) { out <- lapply(sets, intersect, shared); out[vapply(out, length, 1L) > 0] }

# ==== BLOCK 4 (A1): Frohlich et al. Ext. Data Fig. 3c markers -> mouse clusters ======
# Their exact gene groups (GitHub notebook 02_manual_curation_of_cell_types).
# LINC00507 is human-only and drops out. Expected: mouse L4 IT highest for group "4".
# Page 1-2: "Frohlich style" (mean expression, not scaled, white -> black, like their
# figure) for mouse and human; page 3: Seurat style (scaled per gene) for mouse.
froh_sets <- keep_shared(list(`excitatory` = c("SLC17A7", "GLS"), `2/3` = c("CUX2", "RFX3", "LINC00507"),
                              `2-4` = "UNC5D", `4` = c("IL1RAPL2", "CRIM1", "RORB"), `4-6` = "CLSTN2",
                              `5/6` = c("RXFP1", "TOX", "DLC1", "TLE4", "ETV1"), `cluster-specific` = "HTR2C"))
froh_style <- function(obj, title) DotPlot(obj, features = froh_sets, scale = FALSE, cols = c("#f2f4f5", "#0b0b10")) +
  RotatedAxis() + top_down + ggtitle(title)
pdf(file.path(out_dir, "A1_Frohlich_markers_on_mouse.pdf"), width = 11, height = 5)
print(froh_style(mo, "Frohlich et al. 2024 Ext. Data Fig. 3c markers in mouse OFC clusters"))
print(froh_style(hu, "Same markers in human OFC (should look like their Ext. Data Fig. 3c)"))
print(DotPlot(mo, features = froh_sets) + RotatedAxis() + top_down + ggtitle("Mouse OFC clusters, Seurat style (scaled per gene)"))
dev.off()

# ==== BLOCK 5 (A2): our mouse markers -> human clusters =============================
# a) manuscript markers: OTOF (L2/3), RORB + THSD7A/KCNH5/ANKFN1 (L4), ETV1 (L5)
# b) top DEGs (display rule) of L4 IT vs L5 IT and vs L2/3 IT from 01_L4IT_DE.R,
#    restricted to genes with a 1:1 human ortholog present in both datasets.
deg_sets <- list()
for (cmp in names(l4_de_files)) {
  d <- read.csv(l4_de_files[[cmp]])
  d$gene <- orth$human[match(d$gene, orth$mouse)]; d <- d[!is.na(d$gene) & d$gene %in% shared, ]
  deg_sets[[paste0("L4 IT > ", cmp)]] <- pick_display(d, n_signature_genes, +1)
  deg_sets[[paste0(cmp, " > L4 IT")]] <- pick_display(d, n_signature_genes, -1)
}
writeLines(paste0(names(deg_sets), ": ", vapply(deg_sets, paste, "", collapse = ", ")),
           file.path(out_dir, "A2_mouse_layer_DEG_sets_human_symbols.txt"))
dot_sets <- c(keep_shared(list(`L2/3` = "OTOF", `L4` = c("RORB", "THSD7A", "KCNH5", "ANKFN1"), `L5` = "ETV1")),
              lapply(deg_sets, head, n_dot_genes))
seen <- character(0)                         # a gene can appear only once in a dot plot
for (n in names(dot_sets)) { dot_sets[[n]] <- setdiff(dot_sets[[n]], seen); seen <- c(seen, dot_sets[[n]]) }
dot_sets <- dot_sets[vapply(dot_sets, length, 1L) > 0]
pdf(file.path(out_dir, "A2_mouse_markers_on_human.pdf"), width = 16, height = 5.5)
print(DotPlot(hu, features = dot_sets) + RotatedAxis() + top_down +
        ggtitle(sprintf("Mouse layer markers in human OFC clusters (manuscript markers + top %d DEGs per set)", n_dot_genes)))
print(DotPlot(mo, features = dot_sets) + RotatedAxis() + top_down + ggtitle("Same markers in mouse OFC (reference)"))
dev.off()

# ==== BLOCK 6 (D1): label transfer, mouse reference -> human nuclei ===================
# Anchors (pairs of mutually similar mouse/human nuclei) are found in a shared CCA
# space of the variable genes; each human nucleus gets the mouse label voted by its
# nearby anchors. Heatmap rows (human clusters) sum to 1.
mo <- RunPCA(ScaleData(mo, features = hvg, verbose = FALSE), features = hvg, npcs = 30, verbose = FALSE)
hu <- ScaleData(hu, features = hvg, verbose = FALSE)
anchors <- FindTransferAnchors(reference = mo, query = hu, features = hvg, reduction = "cca", dims = 1:30, verbose = FALSE)
pred <- TransferData(anchorset = anchors, refdata = as.character(mo$label), weight.reduction = "cca", dims = 1:30, verbose = FALSE)
hu$predicted_mouse_label <- factor(pred$predicted.id, levels = mouse_order); hu$prediction_score <- pred$prediction.score.max
transfer_heatmap <- function(tab, file, title, xlab, ylab) {
  prop <- prop.table(tab, 1)
  write.csv(as.data.frame.matrix(tab), paste0(file, "_counts.csv"))
  write.csv(round(as.data.frame.matrix(prop), 3), paste0(file, "_proportions.csv"))
  print(round(prop, 2))
  df <- as.data.frame(as.table(prop)); colnames(df) <- c("row", "col", "fraction")
  p <- ggplot(df, aes(col, row, fill = fraction)) + geom_tile() + top_down +
    geom_text(aes(label = ifelse(fraction > 0, sprintf("%.2f", fraction), "")), size = 2.5) +
    scale_fill_gradient(low = "white", high = "#b2182b") +
    labs(title = title, subtitle = "fraction of nuclei per row (rows sum to 1)", x = xlab, y = ylab) +
    theme_minimal() + theme(axis.text.x = element_text(angle = 45, hjust = 1))
  ggsave(paste0(file, ".pdf"), p, width = 7.5, height = 5)
}
transfer_heatmap(table(hu$label, hu$predicted_mouse_label), file.path(out_dir, "D1_label_transfer_mouse_to_human"),
                 "Which mouse type does each human cluster map to?", "Predicted mouse label", "Human cluster")

# ==== BLOCK 7 (D2): label transfer, human reference -> mouse nuclei ====================
# Same method with roles swapped. Rows (mouse clusters) sum to 1.
ref_cells <- unlist(lapply(split(colnames(hu), hu$label), function(x)
  if (length(x) > max_ref_cells_per_label) sample(x, max_ref_cells_per_label) else x))
hu_ref <- subset(hu, cells = ref_cells)
anchors2 <- FindTransferAnchors(reference = hu_ref, query = mo, features = hvg, reduction = "cca", dims = 1:30, verbose = FALSE)
pred2 <- TransferData(anchorset = anchors2, refdata = as.character(hu_ref$label), weight.reduction = "cca", dims = 1:30, verbose = FALSE)
mo$predicted_human_label <- factor(pred2$predicted.id, levels = levels(hu$label)); mo$prediction_score_human <- pred2$prediction.score.max
transfer_heatmap(table(mo$label, mo$predicted_human_label), file.path(out_dir, "D2_label_transfer_human_to_mouse"),
                 "Which human type does each mouse cluster map to?", "Predicted human label (Frohlich et al. 2024)", "Mouse cluster")

# ==== BLOCK 8: save the objects (optional - delete if you don't need them) ===============
saveRDS(list(mouse = mo, human = hu), file.path(out_dir, "cross_species_objects.rds"))
message("Done. See ", normalizePath(out_dir))
