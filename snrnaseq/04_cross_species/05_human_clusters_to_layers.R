# =============================================================================
# 05_human_clusters_to_layers.R
# -----------------------------------------------------------------------------
# PURPOSE: which cortical layer does each human OFC excitatory cluster
# (Frohlich et al. 2024 paper labels, celltypes_final) look like?
# Every human nucleus is compared with the Allen human layer profiles (layers
# dissected before sequencing) and assigned to the best-matching layer.
#
# Useful because:
#   - it shows where Frohlich's clusters sit in the layers WITHOUT relying on their
#     names (e.g. is Exc_L3-5 mostly L4? are Exc_L4-6_1/2/3 L4 or L5?)
#   - it is a positive control: Exc_L2-3 should map to L2/L3, Exc_L5-6_* to L5/L6
#   - no gene selection and no species change (human vs human), so only the
#     platform differs (10x vs SMART-seq)
#
#   - same Allen profiles, areas, sub-layers and genes as 04_human_L4_layer_mapping.R
#     (config/settings.R, section 7)
#
# INPUT : human subset (01_prepare_human_OFC.py), Allen layer profiles (02_prepare_allen_layers.py)
# OUTPUT: results/snrnaseq/human_cluster_layer_mapping/
#   heatmap_human_clusters_all_areas.pdf/.png   clusters x layers (all areas pooled)
#   heatmap_human_clusters_per_area.pdf/.png    one panel per Allen area
#   layer_assignment_proportions.csv, ..._per_donor.csv, ..._per_nucleus.csv
# RUN TIME: ~2-10 min.
# =============================================================================

source(here::here("snrnaseq", "R", "helpers.R"))

# ---- EDIT THIS BLOCK --------------------------------------------------------
max_nuclei_per_cluster <- 3000   # random subset per cluster (speed); NULL = all nuclei
seed    <- 1
out_dir <- res_dir("human_cluster_layer_mapping")
# -----------------------------------------------------------------------------
set.seed(seed)

# ==== BLOCK 1: human nuclei -> log2(CPM + 1) ======================================
hum <- load_human(); h <- hum$counts; hm <- hum$meta; rm(hum)
cl_all <- as.character(hm[[human_label_col]]); names(cl_all) <- colnames(h)
cells <- unlist(lapply(split(colnames(h), cl_all), function(x)
  if (!is.null(max_nuclei_per_cluster) && length(x) > max_nuclei_per_cluster) sample(x, max_nuclei_per_cluster) else x))
lib <- Matrix::colSums(h[, cells]); lib[lib == 0] <- 1
X <- h[, cells] %*% Diagonal(x = 1e6 / lib); X@x <- log2(X@x + 1); dimnames(X) <- list(rownames(h), cells)
rm(h); invisible(gc())

# clusters in layer order (by the layer range in the name: Exc_L2-3 < Exc_L3-5 < Exc_L4-6_1 ...)
layer_sort <- function(x) {
  x <- unique(as.character(x[!is.na(x)]))
  m <- regmatches(x, regexec("L([0-9])(?:[-/]?L?([0-9]))?", x, perl = TRUE))
  first <- vapply(m, function(v) if (length(v)) as.numeric(v[2]) else Inf, 1)
  last  <- vapply(m, function(v) if (length(v) && nzchar(v[3])) as.numeric(v[3]) else if (length(v)) as.numeric(v[2]) else Inf, 1)
  x[order(first, last, x)]
}
clusters <- layer_sort(cl_all[cells])
groups <- lapply(setNames(clusters, clusters), function(k) cells[cl_all[cells] == k])
message("Nuclei per cluster: ", paste(names(groups), lengths(groups), sep = " = ", collapse = ", "))

# ==== BLOCK 2: Allen profiles and layer assignment (same as 04_human_L4_layer_mapping.R) =====
allen <- load_allen_layers(out_dir)
asg <- allen_assign(X, groups, allen)
res <- asg$res; names(res)[names(res) == "group"] <- "cluster"
res$donor <- hm[res$cell, human_donor_col]
write.csv(res, file.path(out_dir, "layer_assignment_per_nucleus.csv"), row.names = FALSE)

# ==== BLOCK 3: fractions per cluster (overall and per donor) =====================
grid <- bind_rows(lapply(allen$areas, function(a) expand.grid(cluster = clusters, area = a,
                                                             layer = allen_area_labels(allen, a), stringsAsFactors = FALSE)))
prop <- res %>% count(cluster, area, layer) %>% group_by(cluster, area) %>% mutate(fraction = n / sum(n)) %>% ungroup()
prop <- grid %>% left_join(prop, by = c("cluster", "area", "layer")) %>% mutate(n = coalesce(n, 0L), fraction = coalesce(fraction, 0))
write.csv(prop, file.path(out_dir, "layer_assignment_proportions.csv"), row.names = FALSE)
per_donor <- res %>% count(cluster, area, donor, layer) %>% group_by(cluster, area, donor) %>% mutate(fraction = n / sum(n)) %>% ungroup()
write.csv(per_donor %>% group_by(cluster, area, layer) %>%
            summarise(mean_fraction = mean(fraction), sd_fraction = sd(fraction), n_donors = n(), .groups = "drop"),
          file.path(out_dir, "layer_assignment_per_donor_summary.csv"), row.names = FALSE)
cat("\nAll areas pooled - fraction of each cluster per layer:\n")
print(round(xtabs(fraction ~ cluster + layer, filter(prop, area == "All areas"))[clusters, allen$mains], 2))

# ==== BLOCK 4: heatmaps (rows = human clusters, top = most superficial) =============
prop$cluster <- factor(prop$cluster, levels = rev(clusters))
prop$layer <- factor(prop$layer, levels = unique(c(allen$mains, allen$info$layer[allen_layer_key(allen$info$layer)])))
prop$area <- factor(prop$area, levels = allen$areas)
heat <- function(d) ggplot(d, aes(layer, cluster, fill = fraction)) + geom_tile(colour = "white", linewidth = 0.5) +
  geom_text(aes(label = ifelse(fraction >= 0.005, sprintf("%.2f", fraction), "")), size = 3) +
  scale_fill_gradient(low = "white", high = "#b2182b", limits = c(0, 1), name = "Fraction\nof nuclei") +
  labs(x = "Assigned Allen layer", y = "Human OFC cluster (Frohlich et al. 2024)") + theme_minimal(base_size = 12) +
  theme(panel.grid = element_blank(), plot.title = element_text(hjust = 0.5, face = "bold"))
p1 <- heat(filter(prop, area == "All areas")) + ggtitle("Human OFC clusters mapped to cortical layers\n(Allen, all areas pooled)")
ggsave(file.path(out_dir, "heatmap_human_clusters_all_areas.pdf"), p1, width = 7, height = 4.8)
ggsave(file.path(out_dir, "heatmap_human_clusters_all_areas.png"), p1, width = 7, height = 4.8, dpi = 300)
n_cols <- prop %>% filter(area != "All areas") %>% distinct(area, layer) %>% count(area)
p2 <- heat(filter(prop, area != "All areas")) + facet_grid(~ area, scales = "free_x", space = "free_x") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) + ggtitle("Human OFC clusters mapped to each Allen area")
ggsave(file.path(out_dir, "heatmap_human_clusters_per_area.pdf"), p2, width = 3 + 0.55 * sum(n_cols$n), height = 4.8)
ggsave(file.path(out_dir, "heatmap_human_clusters_per_area.png"), p2, width = 3 + 0.55 * sum(n_cols$n), height = 4.8, dpi = 300)
message("Done. See ", normalizePath(out_dir))
