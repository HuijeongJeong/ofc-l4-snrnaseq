# =============================================================================
# 01_L4IT_DE.R                                 (Fig. 2E and Fig. S4A)
# -----------------------------------------------------------------------------
# PURPOSE: L4 IT marker genes with the same statistics and DEG rule as the
# MO vs VLO analysis (pseudobulk limma-voom, THE DEG RULE in config/settings.R):
#   - L4 IT vs ALL OTHER excitatory neurons   -> Fig. 2E volcano
#   - L4 IT vs L5 IT                          -> Fig. S4A volcano
#   - L4 IT vs L2/3 IT                        -> table only (used by 03_mouse_vs_human.R and 04_human_L4_layer_mapping.R)
#
#   - Counts summed per group and per mouse x region sample (8 samples). For
#     "all other EN", all non-L4 IT excitatory nuclei of a sample are pooled
#     (as FindMarkers did with ident.2 = everything else).
#   - L4 IT and the comparison group from the SAME sample are compared
#     (paired: ~ sample + group). log2FC > 0 = higher in L4 IT (right side).
#   - Volcano colours and labels as in Fig. 4D (fig4DE_volcano_heatmap.R).
#
# INPUT : excitatory object + DecontX counts, results/snrnaseq/ambient
# OUTPUT: results/snrnaseq/L4IT_DE/
#   DE_L4IT_vs_<group>.csv   full tables (pct_A = L4 IT, pct_B = the other group);
#                            03_mouse_vs_human.R and 04_human_L4_layer_mapping.R read these
#   volcano_<figure>.pdf/.png
# RUN TIME: ~1-3 min.
# =============================================================================

source(here::here("snrnaseq", "R", "helpers.R"))

# ---- EDIT THIS BLOCK --------------------------------------------------------
out_dir <- res_dir("L4IT_DE")
all_EN  <- unname(objects$Excitatory$names)
# A = right side (log2FC > 0); B = one cluster or several (pooled); volcano = figure name or NA (no plot)
comparisons <- list(
  list(A = "L4 IT", B = setdiff(all_EN, "L4 IT"), B_name = "Other EN", volcano = "Fig2E",
       label = c("Cdh13", "Kcnh5", "Rorb", "Thsd7a", "Ankfn1")),
  list(A = "L4 IT", B = "L5 IT", B_name = "L5 IT", volcano = "FigS4A",
       label = c("Rorb", "Thsd7a", "Kcnh5", "Ankfn1", "Cux2", "Etv1", "Grik3", "Cdh13")),
  list(A = "L4 IT", B = "L2/3 IT", B_name = "L2/3 IT", volcano = NA, label = character(0))
)
n_label <- 8          # display-rule genes labelled per side, in addition to each comparison's `label` list
                      # (listed genes are labelled whenever FDR < 0.05 and not ambient)
x_limit <- 8
side_colors <- c(left = "#d9d9d9", right = "#d9d9d9")   # grey shading of |log2FC| > 1; NA = none (as Fig. S4A)
# -----------------------------------------------------------------------------
ambient <- read_ambient()
safe <- function(x) gsub("[^A-Za-z0-9]", "", x)

# ==== BLOCK 1: load the excitatory nuclei ======================================
dat <- load_mouse(objects$Excitatory); counts <- dat$counts; md <- dat$md; rm(dat)

for (cmp in comparisons) {
  message("\n==== ", cmp$A, " vs ", cmp$B_name, " ====")
  # ==== BLOCK 2: paired pseudobulk test ==========================================
  is_A <- md$cluster == cmp$A; is_B <- md$cluster %in% cmp$B
  res <- pb_two_groups(counts, md$sample, is_A, is_B)
  message("Paired samples used: ", paste(attr(res, "samples"), collapse = ", "))

  # ==== BLOCK 3: DEG rule, save table, print the manuscript markers =================
  res <- annotate_degs(res, counts, which(is_A), which(is_B), ambient)
  res$group_A <- cmp$A; res$group_B <- cmp$B_name
  write.csv(res, file.path(out_dir, paste0("DE_", safe(cmp$A), "_vs_", safe(cmp$B_name), ".csv")), row.names = FALSE)
  n <- count_degs(res)
  message(sprintf("DEGs: %d higher in %s, %d higher in %s | removed: low detection %d, ambient %d",
                  n[["n_DEG_up"]], cmp$A, n[["n_DEG_down"]], cmp$B_name, n[["n_removed_low_detection"]], n[["n_removed_ambient"]]))
  for (g in intersect(cmp$label, res$gene)) {
    r <- res[res$gene == g, ]
    message(sprintf("  %-7s log2FC %5.2f (%.1f-fold), FDR %.2g, detected in %.0f%% of %s vs %.0f%% of %s, DEG: %s",
                    g, r$logFC, 2^abs(r$logFC), r$adj.P.Val, 100 * r$pct_A, cmp$A, 100 * r$pct_B, cmp$B_name, r$is_DEG))
  }

  # ==== BLOCK 4: volcano plot ====================================================
  if (is.na(cmp$volcano)) next
  lab <- c(pick_display(res, n_label, -1), pick_display(res, n_label, +1),
           res$gene[res$gene %in% cmp$label & res$adj.P.Val < fdr_cutoff & !res$likely_ambient])
  p <- plot_volcano(res, unique(lab), cmp$B_name, cmp$A, x_limit = x_limit, side_colors = side_colors,
                    title = sprintf("%s vs %s  (%d | %d DEGs)", cmp$B_name, cmp$A, n[["n_DEG_down"]], n[["n_DEG_up"]]))
  ggsave(file.path(out_dir, paste0("volcano_", cmp$volcano, "_", safe(cmp$A), "_vs_", safe(cmp$B_name), ".pdf")), p, width = 7, height = 5.2)
  ggsave(file.path(out_dir, paste0("volcano_", cmp$volcano, "_", safe(cmp$A), "_vs_", safe(cmp$B_name), ".png")), p, width = 7, height = 5.2, dpi = 300)
}
message("\nDone. See ", normalizePath(out_dir))
