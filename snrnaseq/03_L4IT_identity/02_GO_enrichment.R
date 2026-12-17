# =============================================================================
# 02_GO_enrichment.R                                                (Fig. S4B)
# -----------------------------------------------------------------------------
# PURPOSE: Gene Ontology (GO) enrichment of the genes higher (and, optionally,
# lower) in L4 IT, as in the original Fig. S4B, but using the new pseudobulk
# DEGs of 01_L4IT_DE.R (THE DEG RULE, config/settings.R) instead of FindMarkers.
#
# Same method as the manuscript Methods: enrichGO() (clusterProfiler) with
# org.Mm.eg.db; biological process (BP), cellular component (CC) and molecular
# function (MF); GO terms with >= 10 annotated genes; BH-adjusted p < 0.05.
#
# One change worth mentioning in the response: the BACKGROUND ("universe") is
# all genes that were tested in the DE analysis (expressed in these neurons),
# not the whole genome. With the whole genome as background, any neuronal gene
# set looks enriched for neuronal terms just because those genes are expressed
# - the tested-gene background removes that bias. (Set use_tested_background
# <- FALSE to reproduce the original whole-genome background.)
#
# INPUT : results/snrnaseq/L4IT_DE/DE_L4IT_vs_L5IT.csv (01_L4IT_DE.R)
# OUTPUT: results/snrnaseq/GO_L4IT/
#   GO_<comparison>_<direction>.csv   all significant terms (with the genes in each)
#   FigS4B_GO_<comparison>_<direction>.pdf/.png   top terms per ontology
# ONE-TIME SETUP (RStudio Console):
#   BiocManager::install(c("clusterProfiler", "org.Mm.eg.db"))
# RUN TIME: ~1-3 min.
# =============================================================================

source(here::here("snrnaseq", "R", "helpers.R"))
suppressPackageStartupMessages({ library(clusterProfiler); library(org.Mm.eg.db) })

# ---- EDIT THIS BLOCK --------------------------------------------------------
de_files <- c(`L4IT_vs_L5IT` = file.path(results_root, "L4IT_DE/DE_L4IT_vs_L5IT.csv"))       # Fig. S4A comparison
             # add  `L4IT_vs_OtherEN` = file.path(results_root, "L4IT_DE/DE_L4IT_vs_OtherEN.csv")  for the Fig. 2E comparison
directions <- c("up", "down")   # "up" = higher in L4 IT (the original Fig. S4B); "down" = lower in L4 IT
use_tested_background <- TRUE   # TRUE: background = genes tested in the DE analysis (recommended)
                                # FALSE: whole genome (as clusterProfiler's default, original analysis)
ontologies   <- c("BP", "CC", "MF")
min_gs_size  <- 10              # GO terms with >= 10 annotated genes (Methods)
max_gs_size  <- 500             # very broad terms (> 500 genes) are left out (clusterProfiler default)
padj_cutoff  <- 0.05            # BH-adjusted p-value (Methods)
n_top        <- 8               # top terms shown per ontology (original figure: 8; legend says 10 - pick one)
out_dir <- res_dir("GO_L4IT")
# -----------------------------------------------------------------------------

for (cmp in names(de_files)) {
  # ==== BLOCK 1: read the DE table and choose the gene lists ======================
  # Up genes = DEGs (THE DEG RULE) with log2FC > 0 (higher in L4 IT); down = log2FC < 0.
  de <- read.csv(de_files[[cmp]])
  universe <- if (use_tested_background) de$gene else NULL
  for (dir in directions) {
    genes <- de$gene[de$is_DEG & (if (dir == "up") de$logFC > 0 else de$logFC < 0)]
    message(sprintf("\n==== %s, %s: %d DEGs (background: %s) ====", cmp, dir, length(genes),
                    if (is.null(universe)) "whole genome" else paste(length(universe), "tested genes")))
    if (length(genes) < 5) { message("Too few genes - skipped"); next }

    # ==== BLOCK 2: GO enrichment (enrichGO, BP + CC + MF) ===========================
    ego <- enrichGO(gene = genes, universe = universe, OrgDb = org.Mm.eg.db, keyType = "SYMBOL",
                    ont = "ALL", pAdjustMethod = "BH", pvalueCutoff = padj_cutoff, qvalueCutoff = 1,
                    minGSSize = min_gs_size, maxGSSize = max_gs_size, readable = FALSE)
    res <- if (is.null(ego)) data.frame() else as.data.frame(ego)
    res <- res[res$ONTOLOGY %in% ontologies & res$p.adjust < padj_cutoff, , drop = FALSE]
    write.csv(res, file.path(out_dir, sprintf("GO_%s_%s.csv", cmp, dir)), row.names = FALSE)
    message(nrow(res), " significant GO terms (BP ", sum(res$ONTOLOGY == "BP"), ", CC ", sum(res$ONTOLOGY == "CC"),
            ", MF ", sum(res$ONTOLOGY == "MF"), ")")
    if (!nrow(res)) next

    # ==== BLOCK 3: figure - top terms per ontology (style of the original Fig. S4B) ==
    # Bar length = Count (number of DEGs in the term), colour = adjusted p (red =
    # most significant), most significant term at the top of each panel.
    top <- res %>% group_by(ONTOLOGY) %>% slice_min(p.adjust, n = n_top, with_ties = FALSE) %>% ungroup() %>%
      mutate(ONTOLOGY = factor(ONTOLOGY, levels = ontologies,
                               labels = c(BP = "Biological process", CC = "Cellular component", MF = "Molecular function")[ontologies]),
             label = paste0(toupper(substr(Description, 1, 1)), substring(Description, 2)),   # capital first letter
             label = vapply(lapply(label, strwrap, width = 32), paste, "", collapse = "\n"))
    top$key <- factor(paste(top$ONTOLOGY, top$ID, sep = "::"),
                      levels = rev(paste(top$ONTOLOGY, top$ID, sep = "::")[order(top$ONTOLOGY, top$p.adjust)]))
    lab_of <- setNames(top$label, as.character(top$key))
    p <- ggplot(top, aes(Count, key, fill = p.adjust)) + geom_col(width = 0.8) +
      facet_grid(ONTOLOGY ~ ., scales = "free_y", space = "free_y") +
      scale_y_discrete(labels = function(x) lab_of[x]) +
      scale_x_continuous(expand = expansion(mult = c(0, 0.05))) +
      scale_fill_gradient(low = "#e05a5a", high = "#3a7fc1", name = "p.adjust") +
      labs(x = "Count", y = NULL) +
      theme_bw(base_size = 10) +
      theme(strip.background = element_rect(fill = "white"), strip.text.y = element_text(size = 11),
            axis.text.y = element_text(colour = "black", lineheight = 0.85))
    h <- 1 + 0.3 * nrow(top)
    ggsave(file.path(out_dir, sprintf("FigS4B_GO_%s_%s.pdf", cmp, dir)), p, width = 6.5, height = h)
    ggsave(file.path(out_dir, sprintf("FigS4B_GO_%s_%s.png", cmp, dir)), p, width = 6.5, height = h, dpi = 300)
  }
}
message("\nDone. See ", normalizePath(out_dir))
