# =============================================================================
# 04_human_L4_layer_mapping.R
# -----------------------------------------------------------------------------
# PURPOSE: do human OFC neurons that carry the mouse L4 IT signature look like
# layer-4 neurons? Human nuclei (Frohlich et al. 2024) are selected by marker
# genes, then each one is compared with the real layer profiles of the Allen
# human multiple-cortical-areas data (layers dissected before sequencing).
#
# Two ways to select the human nuclei (selection_mode):
#   "markers"   (default) 5 genes UP in mouse L4 IT and 5 genes DOWN in L4 IT
#               (= high in L5 IT or L2/3 IT), chosen automatically from 01_L4IT_DE.R:
#               a nucleus is selected if >= min_up_detected of the up genes and
#               <= max_down_detected of the down genes are detected
#   "RORB_ETV1" RORB detected and ETV1 not detected (with depth check)
#
# Marker choice (BLOCK 3), on top of THE DEG RULE (config/settings.R):
#   - up genes: DEG higher in L4 IT than in BOTH L5 IT and L2/3 IT
#   - down genes: DEG higher in L5 IT (or L2/3 IT) than in L4 IT
#   - reliably ON where high (detected in >= on_min_pct of those mouse nuclei) and
#     OFF where low (<= off_max_pct)   -> presence/absence in one nucleus is meaningful
#   - 1:1 human ortholog, detected in >= min_pct_human of nuclei of at least one
#     human excitatory cluster
#   - ranked by detection difference (pct ON - pct OFF), because the human filter
#     asks "detected or not" in each nucleus. force_up genes are always included.
#
# Then (BLOCKS 6-8), separately for each Allen area (+ all areas pooled):
#   the most layer-variable genes of that area are used (the selection genes are
#   REMOVED, so the result does not just repeat the selection), each nucleus is
#   correlated (Spearman) with every layer profile and assigned to the best layer.
#   Heatmap: fraction of nuclei per layer (rows) and area (columns), for the
#   selected nuclei and, for comparison, all other excitatory nuclei. Areas with
#   sub-layers (e.g. V1C L4ab / L4c) get one row per sub-layer; in areas without
#   sub-layers the L4 tile spans those rows. "All areas" uses whole layers.
#   BLOCK 9: similarity of the Allen layer profiles to each other (checks e.g.
#   whether V1C L4 differs from the L4 of other areas).
#
# INPUT : human subset (01_prepare_human_OFC.py), Allen layer profiles (02_prepare_allen_layers.py),
#         results/snrnaseq/L4IT_DE (01_L4IT_DE.R, only for selection_mode = "markers")
# OUTPUT: results/snrnaseq/human_layer_mapping/
# RUN TIME: ~2-10 min.
# =============================================================================

source(here::here("snrnaseq", "R", "helpers.R"))

# ---- EDIT THIS BLOCK --------------------------------------------------------
selection_mode <- "markers"           # "markers" or "RORB_ETV1"
out_dir <- res_dir("human_layer_mapping")

# --- "markers" mode ---
up_de_files   <- c(`L5 IT` = file.path(results_root, "L4IT_DE/DE_L4IT_vs_L5IT.csv"), `L2/3 IT` = file.path(results_root, "L4IT_DE/DE_L4IT_vs_L23IT.csv"))
n_up          <- 5                    # genes up in L4 IT (vs both comparisons)
n_down        <- c(`L5 IT` = 3, `L2/3 IT` = 2)   # genes down in L4 IT, taken from each comparison
force_up      <- character(0)         # mouse symbols always put in the up set, e.g. c("Rorb"); character(0) = none
on_min_pct    <- 0.50                 # mouse: detected in >= 50% of nuclei of the group where the gene is high
off_max_pct   <- 0.25                 # mouse: detected in <= 25% of nuclei of the group where it is low
min_pct_human <- 0.20                 # human: detected in >= 20% of nuclei of at least one excitatory cluster
min_up_detected   <- 4                # human nucleus: at least this many of the up genes detected ...
max_down_detected <- 1                # ... and at most this many of the down genes
min_umis          <- "median"         # ... and at least this many UMIs ("median" = median of all nuclei),
                                      # so that "down gene not detected" means something
sensitivity_rules <- list(c(5, 0), c(4, 0), c(4, 1), c(3, 0), c(3, 1))   # (min up, max down) combinations reported

# --- "RORB_ETV1" mode ---
rorb_rule         <- "top_fraction"   # "top_fraction": RORB+ = top rorb_top_fraction of all nuclei by a
                                      #   conservative RORB score (no nuclei are dropped for depth)
                                      # "counts": RORB+ = >= rorb_min_counts and >= rorb_min_cpm (old rule)
rorb_top_fraction <- 0.15             # top 15%
rorb_top_sensitivity <- c(0.10, 0.15, 0.25)   # % of each cluster selected is also reported for these
rorb_min_counts <- 1; rorb_min_cpm <- 0          # only used with rorb_rule = "counts"
etv1_max_counts <- 0                              # ETV1-: at most this many ETV1 counts
etv1_depth_aware <- FALSE; etv1_ref_pattern <- "L5-6"; min_expected_etv1 <- 3   # TRUE: ETV1- only in nuclei deep
                                                  # enough to expect >= min_expected_etv1 ETV1 counts (drops many nuclei)

# --- Allen comparison: settings are in config/settings.R (section 7), shared with 05_human_clusters_to_layers.R ---
# -----------------------------------------------------------------------------

# ==== BLOCK 1: human data, log2(CPM + 1) ==========================================
hum <- load_human(); h <- hum$counts; hm <- hum$meta; rm(hum)
cl  <- as.character(hm[[human_label_col]])
lib <- Matrix::colSums(h); lib[lib == 0] <- 1           # total UMIs per nucleus = sequencing depth
h_log <- h %*% Diagonal(x = 1e6 / lib); h_log@x <- log2(h_log@x + 1); dimnames(h_log) <- dimnames(h)
pct_by_cluster <- function(genes) sapply(split(seq_along(cl), cl), function(i) Matrix::rowMeans(h[genes, i, drop = FALSE] > 0))

if (selection_mode == "markers") {
  # ==== BLOCK 2: read the mouse DE tables (01_L4IT_DE.R) and map to human genes ==========
  de <- lapply(up_de_files, read.csv)
  orth <- mouse_to_human(unique(unlist(lapply(de, `[[`, "gene"))))
  orth <- orth[orth$human %in% rownames(h), ]
  hp <- pct_by_cluster(orth$human)                        # human detection per cluster
  orth$max_pct_human <- round(apply(matrix(hp, nrow = nrow(orth)), 1, max), 3)
  orth$human_ok <- orth$max_pct_human >= min_pct_human

  # ==== BLOCK 3: choose the up and down marker genes ===================================
  # Writes marker_gene_candidates.csv: every candidate with all criteria, so you can
  # see why a gene was or was not chosen.
  tab <- Reduce(function(a, b) merge(a, b, by = "gene", all = TRUE), lapply(names(de), function(n) {
    d <- de[[n]][, c("gene", "logFC", "adj.P.Val", "pct_A", "pct_B", "is_DEG")]
    names(d) <- c("gene", paste0(c("logFC", "FDR", "pct_L4IT", "pct_other", "is_DEG"), " [vs ", n, "]")); d }))
  tab <- merge(tab, orth, by.x = "gene", by.y = "mouse", all.x = TRUE)
  col <- function(what, n) tab[[paste0(what, " [vs ", n, "]")]]
  up_ok <- Reduce(`&`, lapply(names(de), function(n) !is.na(col("is_DEG", n)) & col("is_DEG", n) & col("logFC", n) > 0 &
                                 col("pct_L4IT", n) >= on_min_pct & col("pct_other", n) <= off_max_pct))
  tab$up_candidate <- up_ok & !is.na(tab$human_ok) & tab$human_ok
  tab$up_score <- Reduce(pmin, lapply(names(de), function(n) col("pct_L4IT", n) - col("pct_other", n)))
  for (n in names(de)) {
    ok <- !is.na(col("is_DEG", n)) & col("is_DEG", n) & col("logFC", n) < 0 &
      col("pct_other", n) >= on_min_pct & col("pct_L4IT", n) <= off_max_pct & !is.na(tab$human_ok) & tab$human_ok
    tab[[paste0("down_candidate [", n, "]")]] <- ok
    tab[[paste0("down_score [", n, "]")]] <- col("pct_other", n) - col("pct_L4IT", n)
  }
  forced <- intersect(force_up, tab$gene[!is.na(tab$human)])
  up <- head(unique(c(forced, tab$gene[tab$up_candidate][order(-tab$up_score[tab$up_candidate])])), n_up)
  down <- character(0)
  for (n in names(n_down)) {
    ok <- tab[[paste0("down_candidate [", n, "]")]] & !(tab$gene %in% c(up, down))
    down <- c(down, head(tab$gene[ok][order(-tab[[paste0("down_score [", n, "]")]][ok])], n_down[[n]]))
  }
  tab$chosen <- ifelse(tab$gene %in% up, "UP", ifelse(tab$gene %in% down, "DOWN", ""))
  tab <- tab[order(tab$chosen == "", -pmax(tab$up_score, 0, na.rm = TRUE)), ]
  write.csv(tab, file.path(out_dir, "marker_gene_candidates.csv"), row.names = FALSE)
  if (length(up) < n_up || length(down) < sum(n_down)) warning("Fewer marker genes passed than requested - see marker_gene_candidates.csv")
  up_h <- orth$human[match(up, orth$mouse)]; down_h <- orth$human[match(down, orth$mouse)]
  cat("\nUP in L4 IT  :", paste0(up, " (", up_h, ")", collapse = ", "),
      "\nDOWN in L4 IT:", paste0(down, " (", down_h, ")", collapse = ", "), "\n")
  for (g in forced) if (!tab$up_candidate[tab$gene == g]) message("Note: ", g, " is forced into the up set but does not pass all criteria (see the CSV).")
  selection_genes <- c(up_h, down_h)

  # ==== BLOCK 4: select human nuclei =================================================
  n_up_det   <- Matrix::colSums(h[up_h, , drop = FALSE] > 0)
  n_down_det <- Matrix::colSums(h[down_h, , drop = FALSE] > 0)
  umi_cut <- if (identical(min_umis, "median")) median(lib) else min_umis
  deep <- lib >= umi_cut
  message(sprintf("Nuclei with >= %.0f UMIs (deep enough to trust absent down genes): %d of %d", umi_cut, sum(deep), length(deep)))
  status <- ifelse(!deep, "undetermined (too shallow)",
            ifelse(n_up_det >= min_up_detected & n_down_det <= max_down_detected, "selected", "other"))
  sens <- bind_rows(lapply(sensitivity_rules, function(r) {
    s <- deep & n_up_det >= r[1] & n_down_det <= r[2]
    data.frame(rule = sprintf(">= %d up & <= %d down", r[1], r[2]), cluster = c(sort(unique(cl)), "ALL"),
               n_selected = c(tapply(s, cl, sum)[sort(unique(cl))], sum(s)),
               pct_of_deep_nuclei = round(100 * c(tapply(s[deep], cl[deep], mean)[sort(unique(cl))], mean(s[deep])), 1))
  }))
  write.csv(sens, file.path(out_dir, "selection_sensitivity_by_rule.csv"), row.names = FALSE)
  cat("\n% of (deep) nuclei per human cluster selected under different rules:\n")
  print(xtabs(pct_of_deep_nuclei ~ cluster + rule, sens))
  group_name <- sprintf("L4 signature (>= %d/%d up, <= %d/%d down)", min_up_detected, length(up_h), max_down_detected, length(down_h))

} else {
  # ==== BLOCK 5: RORB+ ETV1- selection (alternative) ====================================
  # RORB+ (rorb_rule = "top_fraction"): every nucleus gets a CONSERVATIVE RORB score =
  #   the lower 95% confidence limit of its RORB expression (Poisson), in CPM:
  #   qgamma(0.05, RORB counts) / UMIs x 1e6. A shallow nucleus with a single RORB
  #   count gets a low score (that count could be chance); a deep nucleus with several
  #   counts gets a high one. No nucleus is dropped. RORB+ = the top rorb_top_fraction.
  # (rorb_rule = "counts": >= rorb_min_counts and >= rorb_min_cpm.)
  # ETV1- = <= etv1_max_counts AND (if
  # etv1_depth_aware) deep enough: expected ETV1 counts (ETV1's share of UMIs in
  # the L5-6 clusters x the nucleus' UMIs) >= min_expected_etv1. Shallower nuclei
  # with 0 ETV1 are "undetermined" and left out of both groups.
  rorb <- as.numeric(h["RORB", ]); etv1 <- as.numeric(h["ETV1", ])
  ref <- grepl(etv1_ref_pattern, cl, fixed = TRUE)
  etv1_share <- sum(etv1[ref]) / sum(lib[ref]); expected_etv1 <- etv1_share * lib
  message(sprintf("ETV1 share of UMIs in %s clusters: %.0f CPM -> a nucleus needs >= %.0f UMIs to expect %g ETV1 counts",
                  etv1_ref_pattern, etv1_share * 1e6, min_expected_etv1 / etv1_share, min_expected_etv1))
  diag_tab <- do.call(rbind, lapply(split(seq_along(cl), cl), function(i) data.frame(
    cluster = cl[i[1]], n = length(i), median_UMIs = median(lib[i]), pct_RORB_detected = round(100 * mean(rorb[i] > 0), 1),
    RORB_cpm_median = round(median(rorb[i] / lib[i] * 1e6), 1), pct_ETV1_detected = round(100 * mean(etv1[i] > 0), 1),
    pct_deep_enough_for_ETV1 = round(100 * mean(expected_etv1[i] >= min_expected_etv1), 1))))
  print(diag_tab, row.names = FALSE)
  write.csv(diag_tab, file.path(out_dir, "diagnostic_RORB_ETV1_per_cluster.csv"), row.names = FALSE)
  deep <- if (etv1_depth_aware) expected_etv1 >= min_expected_etv1 else rep(TRUE, length(lib))
  etv1_neg <- etv1 <= etv1_max_counts
  if (rorb_rule == "top_fraction") {
    rorb_score <- ifelse(rorb > 0, qgamma(0.05, shape = rorb) / lib * 1e6, 0)   # conservative RORB CPM
    top_of <- function(f) rorb_score > 0 & rorb_score >= quantile(rorb_score, 1 - f)
    rorb_pos <- top_of(rorb_top_fraction)
    if (mean(rorb > 0) < max(rorb_top_sensitivity, rorb_top_fraction))
      warning(sprintf("Only %.1f%% of nuclei have any RORB count, so larger 'top' fractions select the same nuclei.", 100 * mean(rorb > 0)))
    message(sprintf("RORB+ = top %.0f%% by conservative RORB score (score >= %.1f CPM; at least %d RORB counts in the nuclei selected)",
                    100 * rorb_top_fraction, min(rorb_score[rorb_pos]), min(rorb[rorb_pos])))
    sens <- bind_rows(lapply(rorb_top_sensitivity, function(f) {
      s <- top_of(f) & etv1_neg & deep
      data.frame(rule = sprintf("RORB top %.0f%% & ETV1-", 100 * f), cluster = c(sort(unique(cl)), "ALL"),
                 n_selected = c(tapply(s, cl, sum)[sort(unique(cl))], sum(s)),
                 pct_of_cluster = round(100 * c(tapply(s, cl, mean)[sort(unique(cl))], mean(s)), 1))
    }))
    write.csv(sens, file.path(out_dir, "selection_sensitivity_by_rule.csv"), row.names = FALSE)
    cat("\n% of each human cluster selected (RORB top x% & ETV1-):\n"); print(xtabs(pct_of_cluster ~ cluster + rule, sens))
    group_name <- sprintf("RORB top %.0f%% & ETV1-", 100 * rorb_top_fraction)
  } else {
    rorb_pos <- rorb >= rorb_min_counts & rorb / lib * 1e6 >= rorb_min_cpm
    group_name <- "RORB+ ETV1-"
  }
  status <- ifelse(rorb_pos & etv1_neg, ifelse(deep, "selected", "undetermined (too shallow)"), "other")
  selection_genes <- c("RORB", "ETV1")
}
names(status) <- colnames(h)
tt <- table(cluster = cl, status = status); print(tt)
write.csv(as.data.frame.matrix(tt), file.path(out_dir, "selected_nuclei_per_human_cluster.csv"))
message(sprintf("Selected: %d nuclei (%.1f%%)", sum(status == "selected"), 100 * mean(status == "selected")))

# ==== BLOCK 6: Allen layer profiles (settings in config/settings.R, section 7) ==============
allen  <- load_allen_layers(out_dir)
prof <- allen$prof; info <- allen$info; mains <- allen$mains; areas <- allen$areas
area_labels <- function(a) allen_area_labels(allen, a)
layer_key <- allen_layer_key

# ==== BLOCK 7: assign every nucleus to its best-matching layer, per area ==================
# The selection genes are removed from the comparison (no circularity).
groups <- setNames(list(colnames(h)[status == "selected"], colnames(h)[status == "other"]), c(group_name, "Other excitatory"))
asg <- allen_assign(h_log, groups, allen, exclude = selection_genes)
res <- asg$res; genes_used <- asg$genes_used
res$donor <- hm[res$cell, human_donor_col]; res$human_cluster <- hm[res$cell, human_label_col]
write.csv(res, file.path(out_dir, "layer_assignment_per_nucleus.csv"), row.names = FALSE)
writeLines(paste0(names(genes_used), ": ", vapply(genes_used, paste, "", collapse = ", ")), file.path(out_dir, "genes_used_per_area.txt"))

# ==== BLOCK 8: proportions (overall and per donor) and heatmaps =========================
# Each area's fractions are over the layers (or sub-layers) of that area and sum to 1.
grid <- bind_rows(lapply(areas, function(a) expand.grid(group = names(groups), area = a, layer = area_labels(a), stringsAsFactors = FALSE)))
prop <- res %>% count(group, area, layer) %>% group_by(group, area) %>% mutate(fraction = n / sum(n)) %>% ungroup()
prop <- grid %>% left_join(prop, by = c("group", "area", "layer")) %>% mutate(n = coalesce(n, 0L), fraction = coalesce(fraction, 0))
write.csv(prop, file.path(out_dir, "layer_assignment_proportions.csv"), row.names = FALSE)
donor_prop <- res %>% count(group, area, donor, layer) %>% group_by(group, area, donor) %>% mutate(fraction = n / sum(n)) %>% ungroup()
write.csv(donor_prop %>% group_by(group, area, layer) %>%
            summarise(mean_fraction = mean(fraction), sd_fraction = sd(fraction), n_donors = n(), .groups = "drop"),
          file.path(out_dir, "layer_assignment_per_donor_summary.csv"), row.names = FALSE)

# Heatmap rows: one row per sub-layer where any area has sub-layers (L4ab, L4c ...),
# otherwise one row per layer. A whole-layer tile (e.g. L4 of MTG) spans its sub-layer rows.
row_def <- bind_rows(lapply(mains, function(M) {
  subs <- sort(unique(info$layer[info$main == M & info$layer != M]))
  data.frame(main = M, row = if (length(subs)) subs else M)
}))
row_def$y <- rev(seq_len(nrow(row_def)))                  # first layer at the top
span <- function(lab) {                                    # y range of a tile
  if (lab %in% row_def$row) { y <- row_def$y[row_def$row == lab]; c(y - 0.5, y + 0.5) }
  else { y <- row_def$y[row_def$main == sub("[a-z]+$", "", lab)]; c(min(y) - 0.5, max(y) + 0.5) }
}
yr <- t(vapply(prop$layer, span, numeric(2)))
prop$ymin <- yr[, 1]; prop$ymax <- yr[, 2]; prop$x <- match(prop$area, areas)
prop$group <- factor(prop$group, levels = names(groups))
n_lab <- sapply(groups, length)
has_sub <- any(row_def$row != row_def$main)
heat <- function(d, title) ggplot(d) +
  geom_rect(aes(xmin = x - 0.5, xmax = x + 0.5, ymin = ymin, ymax = ymax, fill = fraction), colour = "white", linewidth = 0.6) +
  geom_text(aes(x = x, y = (ymin + ymax) / 2, label = sprintf("%.2f", fraction)), size = 3.2) +
  scale_fill_gradient(low = "white", high = "#b2182b", limits = c(0, 1), name = "Fraction\nof nuclei") +
  scale_x_continuous(breaks = seq_along(areas), labels = areas, expand = c(0, 0)) +
  scale_y_continuous(breaks = row_def$y, labels = row_def$row, expand = c(0, 0)) +
  labs(x = "Allen reference area", y = "Assigned layer", title = title,
       caption = if (has_sub) "Areas dissected without sub-layers: one tile spans the sub-layer rows (e.g. L4 = L4ab + L4c)" else NULL) +
  theme_minimal(base_size = 12) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), panel.grid = element_blank(),
        plot.title = element_text(hjust = 0.5, face = "bold"), plot.caption = element_text(size = 8, colour = "grey40"))
h_in <- 1.8 + 0.42 * nrow(row_def)
p1 <- heat(filter(prop, group == group_name), sprintf("Human OFC: %s (n = %d)", group_name, n_lab[[group_name]]))
ggsave(file.path(out_dir, "heatmap_selected_layer_by_area.pdf"), p1, width = 7, height = h_in)
ggsave(file.path(out_dir, "heatmap_selected_layer_by_area.png"), p1, width = 7, height = h_in, dpi = 300)
p2 <- heat(prop, NULL) + facet_wrap(~ group, labeller = labeller(group = function(g) sprintf("%s (n = %d)", g, n_lab[g])))
ggsave(file.path(out_dir, "heatmap_selected_vs_other_excitatory.pdf"), p2, width = 12, height = h_in + 0.3)
ggsave(file.path(out_dir, "heatmap_selected_vs_other_excitatory.png"), p2, width = 12, height = h_in + 0.3, dpi = 300)
print(as.data.frame(prop %>% filter(group == group_name, area == "All areas") %>% select(layer, n, fraction)))

# ==== BLOCK 9: how similar are the Allen layer profiles to each other? (check - optional) ===
# Spearman correlation between every area x layer profile, using the 2000 most
# variable genes after centring each area (gene minus its mean across that area's
# layers), so the comparison is about layer identity, not area-wide differences.
# If V1C L4c correlates poorly with the L4 of other areas, V1's L4 is unusual -
# which would explain why OFC nuclei never map to it.
# Output: allen_profile_similarity.pdf/.png/.csv
ord <- info[order(match(info$main, mains), info$layer, info$area), ]
Pa <- as.matrix(prof[, ord$group, drop = FALSE]); Pa <- Pa[apply(Pa, 1, max) >= allen_min_profile_expr, , drop = FALSE]
for (a in unique(ord$area)) { j <- ord$area == a; Pa[, j] <- Pa[, j] - rowMeans(Pa[, j, drop = FALSE]) }
Pa <- Pa[order(-apply(Pa, 1, var))[seq_len(min(2000, nrow(Pa)))], , drop = FALSE]
sim <- cor(Pa, method = "spearman"); dimnames(sim) <- list(paste(ord$area, ord$layer), paste(ord$area, ord$layer))
write.csv(round(sim, 3), file.path(out_dir, "allen_profile_similarity.csv"))
sd <- as.data.frame(as.table(sim)); colnames(sd) <- c("a", "b", "rho")
sd$a <- factor(sd$a, levels = rownames(sim)); sd$b <- factor(sd$b, levels = rev(rownames(sim)))
ps <- ggplot(sd, aes(a, b, fill = rho)) + geom_tile() +
  scale_fill_gradient2(low = "#2166ac", mid = "white", high = "#b2182b", limits = c(-1, 1), name = "Spearman\nrho") +
  labs(x = NULL, y = NULL, title = "Similarity of Allen layer profiles (centred within each area)") +
  theme_minimal(base_size = 10) + theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5), panel.grid = element_blank())
sz <- 2.5 + 0.22 * nrow(sim)
ggsave(file.path(out_dir, "allen_profile_similarity.pdf"), ps, width = sz + 1, height = sz)
ggsave(file.path(out_dir, "allen_profile_similarity.png"), ps, width = sz + 1, height = sz, dpi = 200)
message("Done. See ", normalizePath(out_dir))
