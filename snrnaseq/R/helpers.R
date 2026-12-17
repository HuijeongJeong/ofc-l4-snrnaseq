# =============================================================================
# R/helpers.R  -  SHARED FUNCTIONS
# -----------------------------------------------------------------------------
# You do NOT run this file yourself, and you don't need to edit it. Every R
# script starts with  source(here::here("snrnaseq", "R", "helpers.R")), which loads the packages, the
# shared settings (config/settings.R) and the functions below.
#
# Most important function: annotate_degs(). It applies THE DEG RULE (set in
# config/settings.R) and is used by every DE analysis, so all DEG counts, volcano
# plots, heatmaps and marker lists follow exactly the same criteria.
# =============================================================================

suppressPackageStartupMessages({
  library(Seurat); library(Matrix); library(edgeR); library(limma)
  library(ggplot2); library(dplyr)
})
source(here::here("config", "settings.R"))

# =============================================================================
# BLOCK A. Reading the mouse data
# =============================================================================

# get_counts(): raw UMI counts from a Seurat object (v4 or v5).
get_counts <- function(obj, assay = "RNA") {
  a <- obj[[assay]]
  if (inherits(a, "Assay5")) {
    if (sum(grepl("^counts", SeuratObject::Layers(a))) > 1) {   # samples merged but layers never joined
      obj[[assay]] <- SeuratObject::JoinLayers(a); a <- obj[[assay]]
    }
    m <- SeuratObject::LayerData(a, layer = "counts")
  } else {
    m <- tryCatch(SeuratObject::LayerData(a, layer = "counts"),
                  error = function(e) tryCatch(SeuratObject::GetAssayData(obj, assay = assay, layer = "counts"),
                                               error = function(e2) SeuratObject::GetAssayData(obj, assay = assay, slot = "counts")))
  }
  if (nrow(m) == 0) stop("The '", assay, "' assay has no raw counts in it.")
  v <- m@x[seq_len(min(1e5, length(m@x)))]
  if (any(abs(v - round(v)) > 1e-6)) stop("The '", assay, "' counts are not whole numbers - these are not raw UMI counts.")
  m
}

# load_counts(): the DecontX-corrected counts (counts_file) for the nuclei of `obj`.
# The big matrix is read once and kept in memory for the next object.
.counts_cache <- new.env()
load_counts <- function(obj, file = counts_file) {
  if (is.null(file)) return(get_counts(obj, "RNA"))
  if (!file.exists(file)) stop("Not found: ", file, "\n  Run 01_preprocessing/01_ambient_decontx.R (DecontX) first.")
  if (is.null(.counts_cache[[file]])) {
    message("Reading corrected counts from ", file, " ...")
    .counts_cache[[file]] <- readRDS(file)
  }
  m <- .counts_cache[[file]]
  cells <- colnames(obj); found <- cells %in% colnames(m)
  message(sprintf("  %d of %d nuclei found in the corrected matrix", sum(found), length(cells)))
  if (mean(found) < 0.95) stop("Most nuclei were not found in the corrected matrix - the cell names differ.")
  m[, cells[found], drop = FALSE]
}

# drop_technical_genes(): remove mitochondrial (mt-) genes. Their MO/VLO
# differences reflect nuclei-preparation quality, not biology. Malat1 is kept.
drop_technical_genes <- function(counts, extra = character(0)) {
  drop <- grepl("^mt-", rownames(counts), ignore.case = TRUE) | rownames(counts) %in% extra
  message(sprintf("  Excluding %d mitochondrial genes", sum(drop)))
  counts[!drop, , drop = FALSE]
}

# standardize_region(): "mOFC"/"vlOFC" -> "MO"/"VLO".
standardize_region <- function(x) {
  x <- as.character(x)
  map <- c(MO = "MO", mOFC = "MO", mofc = "MO", MOFC = "MO", VLO = "VLO", vlOFC = "VLO", vlofc = "VLO", VLOFC = "VLO")
  out <- unname(map[x]); bad <- unique(x[is.na(out)])
  if (length(bad)) stop("Unrecognised region label(s): ", paste(bad, collapse = ", "), " - add them to standardize_region().")
  out
}

# apply_cluster_names(): cluster numbers -> names, in the order given in config/settings.R.
apply_cluster_names <- function(x, nm = NULL) {
  x <- as.character(x)
  if (is.null(nm)) return(factor(x, levels = sort(unique(x))))
  hit <- x %in% names(nm); x[hit] <- nm[x[hit]]
  droplevels(factor(x, levels = unique(c(unname(nm), sort(unique(x))))))
}

# load_mouse(): everything the DE scripts need from one object.
# Returns counts (DecontX, mt- removed) and a metadata table with the columns
# cluster, mouse, region (MO/VLO) and sample (mouse__region), in the same order.
load_mouse <- function(cfg) {
  if (!file.exists(path.expand(cfg$path))) stop("File not found: ", cfg$path)
  message("Loading ", cfg$path, " ...")
  obj    <- readRDS(cfg$path)
  counts <- drop_technical_genes(load_counts(obj))
  md     <- obj@meta.data[colnames(counts), , drop = FALSE]
  rm(obj); invisible(gc())
  data.frame(row.names = rownames(md),
             cluster = apply_cluster_names(md[[cfg$cluster_col]], cfg$names),
             mouse   = as.character(md[[mouse_col]]),
             region  = standardize_region(md[[region_col]])) -> meta
  meta$sample <- paste(meta$mouse, meta$region, sep = "__")
  list(counts = counts, md = meta)
}

# read_ambient(): the likely-ambient gene list from 02_flag_ambient_genes.R (empty if switched off).
read_ambient <- function() {
  if (is.null(ambient_gene_file)) return(character(0))
  if (!file.exists(ambient_gene_file)) stop("Not found: ", ambient_gene_file, "\n  Run 01_preprocessing/02_flag_ambient_genes.R first.")
  read.csv(ambient_gene_file)$gene
}

# =============================================================================
# BLOCK B. Pseudobulk and limma-voom
# =============================================================================

# make_pseudobulk(): sum the counts of all nuclei with the same label.
make_pseudobulk <- function(counts, sample) {
  sample <- factor(sample)
  design <- Matrix::sparse.model.matrix(~ 0 + sample); colnames(design) <- levels(sample)
  as.matrix(counts %*% design)
}

# mice_with_both_regions(): mice that have >= min_nuclei_per_sample nuclei in BOTH
# MO and VLO for one cluster (only these mice are used for that cluster).
mice_with_both_regions <- function(mouse, region, min_n = min_nuclei_per_sample) {
  n <- table(paste(mouse, region, sep = "__")); ok <- names(n)[n >= min_n]
  m <- unique(sub("__.*", "", ok))
  sort(m[vapply(m, function(x) all(paste(x, c("MO", "VLO"), sep = "__") %in% ok), logical(1))])
}

# run_limma_voom(): paired MO vs VLO test on one cluster's pseudobulk.
# Model ~ mouse + region. logFC > 0 = higher in VLO.
run_limma_voom <- function(pb, mouse, region) {
  region <- factor(region, levels = c("MO", "VLO")); mouse <- factor(mouse)
  dge <- DGEList(counts = pb)
  dge <- dge[filterByExpr(dge, group = region), , keep.lib.sizes = FALSE]
  dge <- calcNormFactors(dge)
  design <- if (nlevels(mouse) > 1) model.matrix(~ mouse + region) else model.matrix(~ region)
  fit <- eBayes(lmFit(voom(dge, design), design))
  res <- topTable(fit, coef = "regionVLO", number = Inf, sort.by = "P")
  data.frame(gene = rownames(res), res[, c("logFC", "AveExpr", "t", "P.Value", "adj.P.Val")], row.names = NULL)
}

# pb_two_groups(): paired comparison of two groups of nuclei that come from the
# same samples (e.g. L4 IT vs L5 IT; each mouse x region sample contributes one
# pseudobulk column per group). Model ~ sample + group. logFC > 0 = higher in A.
pb_two_groups <- function(counts, sample, is_A, is_B, min_n = min_nuclei_per_sample) {
  keep <- is_A | is_B
  col  <- paste(sample[keep], ifelse(is_A[keep], "A", "B"), sep = "@@")   # "@@": sample names already contain "__"
  pb   <- make_pseudobulk(counts[, keep, drop = FALSE], col)
  n    <- table(col); pb <- pb[, colnames(pb) %in% names(n)[n >= min_n], drop = FALSE]
  s_of <- sub("@@.*", "", colnames(pb)); g_of <- sub(".*@@", "", colnames(pb))
  both <- s_of %in% names(which(table(s_of) == 2))        # samples that have both groups
  pb <- pb[, both, drop = FALSE]; s_of <- s_of[both]; g_of <- g_of[both]
  if (length(unique(s_of)) < 3) stop("Fewer than 3 samples contain both groups.")
  grp <- factor(g_of, levels = c("B", "A"))
  dge <- DGEList(pb); dge <- dge[filterByExpr(dge, group = grp), , keep.lib.sizes = FALSE]
  dge <- calcNormFactors(dge)
  design <- model.matrix(~ factor(s_of) + grp)
  fit <- eBayes(lmFit(voom(dge, design), design))
  res <- topTable(fit, coef = "grpA", number = Inf, sort.by = "P")
  out <- data.frame(gene = rownames(res), res[, c("logFC", "AveExpr", "t", "P.Value", "adj.P.Val")], row.names = NULL)
  attr(out, "samples") <- unique(s_of)
  attr(out, "nuclei_per_column") <- n[colnames(pb)]
  out
}

# =============================================================================
# BLOCK C. THE DEG RULE and THE DISPLAY RULE
# =============================================================================

# annotate_degs(): adds to a limma table
#   pct_A, pct_B      fraction of nuclei with >= 1 count in group A (logFC > 0 side)
#                     and group B (logFC < 0 side)
#   passes_stats      FDR < fdr_cutoff and |logFC| > lfc_cutoff
#   passes_detection  pct_A or pct_B >= min_pct_detect
#   likely_ambient    on the ambient list (02_flag_ambient_genes.R)
#   is_DEG            all three: passes_stats & passes_detection & !likely_ambient
#   display_ok        is_DEG and AveExpr above the median (display rule)
#   category          for colouring volcano plots
annotate_degs <- function(res, counts, cells_A, cells_B, ambient = character(0)) {
  pct <- function(cells) as.numeric(Matrix::rowMeans(counts[res$gene, cells, drop = FALSE] > 0))
  res$pct_A <- round(pct(cells_A), 3)
  res$pct_B <- round(pct(cells_B), 3)
  res$passes_stats     <- res$adj.P.Val < fdr_cutoff & abs(res$logFC) > lfc_cutoff
  res$passes_detection <- pmax(res$pct_A, res$pct_B) >= min_pct_detect
  res$likely_ambient   <- res$gene %in% ambient
  res$is_DEG <- res$passes_stats & res$passes_detection & !res$likely_ambient
  ae_cut <- if (identical(display_min_AveExpr, "median")) median(res$AveExpr) else display_min_AveExpr
  res$display_ok <- res$is_DEG & res$AveExpr > ae_cut
  res$category <- factor(case_when(
    res$likely_ambient & res$adj.P.Val < fdr_cutoff ~ "likely ambient (excluded)",
    res$passes_stats & !res$passes_detection         ~ "low detection (excluded)",
    res$is_DEG                                       ~ "DEG",
    res$adj.P.Val < fdr_cutoff                       ~ "FDR < 0.05 only",
    TRUE                                             ~ "NS"), levels = names(volcano_colors))
  res
}

# count_degs(): the numbers reported everywhere (n_DEG is THE number).
count_degs <- function(res) {
  c(n_DEG = sum(res$is_DEG), n_DEG_up = sum(res$is_DEG & res$logFC > 0), n_DEG_down = sum(res$is_DEG & res$logFC < 0),
    n_pass_stats = sum(res$passes_stats),
    n_removed_low_detection = sum(res$passes_stats & !res$passes_detection & !res$likely_ambient),
    n_removed_ambient = sum(res$passes_stats & res$likely_ambient),
    n_FDR_only = sum(res$adj.P.Val < fdr_cutoff & !res$likely_ambient))
}

# pick_display(): the top-n display genes on one side (side = +1: logFC > 0, -1: logFC < 0).
pick_display <- function(res, n, side) {
  d <- res[res$display_ok & sign(res$logFC) == side, ]
  head(d$gene[order(-abs(d$logFC))], n)
}

# =============================================================================
# BLOCK D. Volcano plot (same look in every figure)
# =============================================================================
volcano_colors <- c(`DEG` = "red2", `FDR < 0.05 only` = "royalblue", NS = "grey30",
                    `low detection (excluded)` = "#f2a7a7", `likely ambient (excluded)` = "grey75")
volcano_legend <- c(`DEG` = sprintf("FDR < %g & |log2FC| > %g", fdr_cutoff, lfc_cutoff),
                    `FDR < 0.05 only` = sprintf("FDR < %g", fdr_cutoff), NS = "NS",
                    `low detection (excluded)` = sprintf("detected in < %d%% of nuclei (excluded)", round(100 * min_pct_detect)),
                    `likely ambient (excluded)` = "likely ambient (excluded)")

# plot_volcano(): with volcano_hide_excluded = TRUE (config/settings.R), genes detected in
# < 25% of nuclei in both groups and likely-ambient genes are not drawn at all.
# res = annotated table, labels = genes to name,
# left_name / right_name = what logFC < 0 / > 0 mean, side_colors = shading of
# |log2FC| > lfc_cutoff on the left / right (NA = no shading).
plot_volcano <- function(res, labels, left_name, right_name, title = NULL, x_limit = 8,
                         side_colors = c(left = NA, right = NA), label_size = 3.2) {
  if (volcano_hide_excluded) res <- res[res$passes_detection & !res$likely_ambient, ]   # drop excluded genes entirely
  shown <- if (volcano_hide_excluded) c("DEG", "FDR < 0.05 only", "NS") else names(volcano_colors)
  d <- res %>% mutate(nlp = -log10(pmax(adj.P.Val, 1e-300)),
                      x = pmax(pmin(logFC, x_limit), -x_limit),
                      beyond = ifelse(abs(logFC) > x_limit, "beyond axis", "within axis"))
  lab <- d[d$gene %in% labels, ]
  ytop <- max(c(d$nlp, -log10(fdr_cutoff)), na.rm = TRUE) * 1.05
  ybr  <- ytop * 1.06; ymax <- ytop * 1.14
  p <- ggplot(d, aes(x, nlp))
  if (!is.na(side_colors[["left"]]))  p <- p + annotate("rect", xmin = -x_limit, xmax = -lfc_cutoff, ymin = -Inf, ymax = ytop,
                                                        fill = side_colors[["left"]], alpha = 0.3)
  if (!is.na(side_colors[["right"]])) p <- p + annotate("rect", xmin = lfc_cutoff, xmax = x_limit, ymin = -Inf, ymax = ytop,
                                                        fill = side_colors[["right"]], alpha = 0.3)
  p + annotate("segment", x = -x_limit, xend = -lfc_cutoff, y = ybr, yend = ybr, colour = "grey60", linewidth = 0.8) +
    annotate("segment", x = lfc_cutoff, xend = x_limit, y = ybr, yend = ybr, colour = "grey60", linewidth = 0.8) +
    annotate("text", x = -(x_limit + lfc_cutoff) / 2, y = ybr, label = paste0(left_name, "-enriched"),  vjust = -0.6, size = 3.6) +
    annotate("text", x =  (x_limit + lfc_cutoff) / 2, y = ybr, label = paste0(right_name, "-enriched"), vjust = -0.6, size = 3.6) +
    geom_vline(xintercept = c(-lfc_cutoff, lfc_cutoff), linetype = "dashed", linewidth = 0.3) +
    geom_hline(yintercept = -log10(fdr_cutoff), linetype = "dashed", linewidth = 0.3) +
    geom_point(aes(colour = category, shape = beyond), size = 1.6, alpha = 0.6) +
    ggrepel::geom_text_repel(data = lab, aes(label = gene), size = label_size, colour = "black", max.overlaps = 40,
                             segment.size = 0.2, min.segment.length = 0) +
    scale_colour_manual(values = volcano_colors, labels = volcano_legend[shown], breaks = shown, limits = shown, name = NULL) +
    scale_shape_manual(values = c(`within axis` = 16, `beyond axis` = 17), breaks = "beyond axis",
                       labels = paste0("|log2FC| > ", x_limit, " (drawn at edge)"), name = NULL, drop = FALSE) +
    scale_x_continuous(limits = c(-x_limit, x_limit), breaks = seq(-x_limit, x_limit, by = 2), expand = c(0.01, 0)) +
    scale_y_continuous(limits = c(0, ymax), expand = expansion(mult = c(0.01, 0))) +
    labs(title = title, x = expression(Log[2]~fold~change), y = expression(-Log[10]~FDR)) +
    guides(colour = guide_legend(ncol = 2, override.aes = list(size = 3, alpha = 1)),
           shape = guide_legend(override.aes = list(size = 3))) +
    theme_classic(base_size = 13) +
    theme(panel.grid.major = element_line(colour = "grey90", linewidth = 0.3),
          plot.title = element_text(face = "bold", hjust = 0.5), legend.position = "top",
          legend.box = "vertical", legend.spacing.y = unit(0, "pt"), legend.text = element_text(size = 9))
}

# =============================================================================
# BLOCK E. Human data and mouse -> human gene names
# =============================================================================

# mouse_to_human(): one-to-one orthologs (babelgene). Returns a table mouse / human.
mouse_to_human <- function(mouse_genes) {
  if (!requireNamespace("babelgene", quietly = TRUE)) install.packages("babelgene")
  o <- babelgene::orthologs(genes = mouse_genes, species = "mouse", human = FALSE, top = TRUE)
  o <- o[, c("symbol", "human_symbol")]
  o <- o[!duplicated(o$symbol) & !duplicated(o$human_symbol) & o$symbol %in% mouse_genes, ]
  setNames(o, c("mouse", "human"))
}

# load_human(): the human OFC subset made by 01_prepare_human_OFC.py (counts + metadata).
load_human <- function(dir = human_dir) {
  message("Loading human subset from ", dir, " ...")
  h <- as(Matrix::readMM(file.path(dir, "counts.mtx")), "CsparseMatrix")
  rownames(h) <- make.unique(readLines(file.path(dir, "genes.tsv")))
  colnames(h) <- readLines(file.path(dir, "barcodes.tsv"))
  meta <- read.csv(file.path(dir, "metadata.csv"), row.names = 1, check.names = FALSE)[colnames(h), , drop = FALSE]
  raw  <- as.logical(readLines(file.path(dir, "counts_are_raw.txt")))
  list(counts = h, meta = meta, raw = raw)
}

# get_data() / set_data(): log-normalised "data" layer (Seurat v5 layer / v4 slot).
get_data <- function(obj, which = "data") {
  tryCatch(SeuratObject::GetAssayData(obj, layer = which), error = function(e) SeuratObject::GetAssayData(obj, slot = which))
}
set_data <- function(obj, new, which = "data") {
  tryCatch(SeuratObject::SetAssayData(obj, layer = which, new.data = new),
           error = function(e) SeuratObject::SetAssayData(obj, slot = which, new.data = new))
}

# =============================================================================
# BLOCK F. Allen human layer profiles (04_human_L4_layer_mapping.R)
# =============================================================================
# load_allen_layers(): the area x layer profiles made by 02_prepare_allen_layers.py, with the
# Allen settings of config/settings.R applied (sub-layers, dropped layers/areas).
# Returns prof (genes x profiles), info (one row per profile: group, area, layer,
# main = whole layer, n_cells), mains (whole layers in order), pooled ("All areas":
# whole layers pooled over areas, nuclei-weighted) and areas.
allen_layer_key <- function(x) { n <- suppressWarnings(as.numeric(sub("^L?([0-9]).*$", "\\1", x))); order(ifelse(is.na(n), 99, n), x) }
load_allen_layers <- function(out_dir = NULL) {
  prof <- read.csv(file.path(allen_dir, "layer_profiles_log2cpm.csv"), row.names = 1, check.names = FALSE)
  info <- read.csv(file.path(allen_dir, "layer_profiles_info.csv"))
  info <- info[info$n_cells > 0 & info$group %in% colnames(prof) & !info$area %in% allen_exclude_areas, ]
  info$main <- sub("[a-z]+$", "", info$layer)                  # L4ab / L4c -> L4, L5a -> L5 ...
  info <- info[!info$main %in% allen_drop_layers, ]
  merge_by <- function(inf, key) {                              # nuclei-weighted average of profiles
    keys <- unique(key)
    m <- sapply(keys, function(k) { g <- inf[key == k, ]; as.matrix(prof[, g$group, drop = FALSE]) %*% (g$n_cells / sum(g$n_cells)) })
    matrix(m, ncol = length(keys), dimnames = list(rownames(prof), keys))
  }
  if (!allen_split_sublayers) {
    key <- paste0(info$area, "__", info$main)
    prof <- merge_by(info, key)
    info <- info %>% mutate(group = key, layer = main) %>% group_by(group, area, layer, main) %>%
      summarise(n_cells = sum(n_cells), .groups = "drop") %>% as.data.frame()
  }
  info <- info[info$n_cells >= allen_min_layer_cells, ]
  if (!is.null(allen_require_layer)) {
    no_layer <- setdiff(unique(info$area), info$area[info$main == allen_require_layer])
    if (length(no_layer)) message("Dropped (no ", allen_require_layer, " profile): ", paste(no_layer, collapse = ", "))
    info <- info[!info$area %in% no_layer, ]
  }
  cat("\nAllen excitatory nuclei per layer x area used:\n"); print(xtabs(n_cells ~ layer + area, info))
  if (!is.null(out_dir)) write.csv(as.data.frame.matrix(xtabs(n_cells ~ layer + area, info)),
                                   file.path(out_dir, "allen_nuclei_per_layer_area_used.csv"))
  mains <- unique(info$main); mains <- mains[allen_layer_key(mains)]
  list(prof = prof, info = info, mains = mains, pooled = merge_by(info, info$main)[, mains, drop = FALSE],
       areas = c(sort(unique(info$area)), "All areas"))
}
allen_area_labels <- function(allen, a) if (a == "All areas") allen$mains else {
  l <- allen$info$layer[allen$info$area == a]; l[allen_layer_key(l)] }

# allen_assign(): every nucleus (columns of X = log2(CPM+1), genes with the same
# symbols as the Allen data) is correlated (Spearman) with each layer profile of
# each area and assigned to the best one. Per area, the allen_n_genes most
# layer-variable genes are used (genes in `exclude` are never used).
# groups = named list of column names of X. Returns list(res, genes_used).
allen_assign <- function(X, groups, allen, exclude = character(0)) {
  shared <- setdiff(intersect(rownames(allen$prof), rownames(X)), exclude)
  message(length(shared), " genes shared with the Allen data", if (length(exclude)) paste0(" (excluded: ", paste(exclude, collapse = ", "), ")") else "")
  rank_cols <- function(m) apply(m, 2, rank)
  res <- list(); genes_used <- list()
  for (a in allen$areas) {
    P <- if (a == "All areas") allen$pooled else { g <- allen$info[allen$info$area == a, ]; g <- g[allen_layer_key(g$layer), ]
      m <- as.matrix(allen$prof[, g$group, drop = FALSE]); colnames(m) <- g$layer; m }
    P <- P[shared, , drop = FALSE]; P <- P[apply(P, 1, max) >= allen_min_profile_expr, , drop = FALSE]
    P <- P[order(-apply(P, 1, var))[seq_len(min(allen_n_genes, nrow(P)))], , drop = FALSE]
    if (allen_center_profiles) P <- P - rowMeans(P)
    genes_used[[a]] <- rownames(P); Pr <- rank_cols(P)
    for (gname in names(groups)) {
      cells <- groups[[gname]]; if (!length(cells)) next
      r <- cor(rank_cols(as.matrix(X[rownames(P), cells, drop = FALSE])), Pr); r[is.na(r)] <- -1
      srt <- t(apply(r, 1, sort, decreasing = TRUE))
      res[[paste(a, gname)]] <- data.frame(cell = cells, layer = colnames(P)[apply(r, 1, which.max)], rho = srt[, 1],
                                           margin = if (ncol(P) > 1) srt[, 1] - srt[, 2] else NA, area = a, group = gname)
    }
    message(sprintf("  %-10s %d layers (%s), %d genes", a, ncol(P), paste(colnames(P), collapse = ", "), nrow(P)))
  }
  list(res = bind_rows(res), genes_used = genes_used)
}
