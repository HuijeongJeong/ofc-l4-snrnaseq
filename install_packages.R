# One-time setup of the R packages used by snrnaseq/ (R >= 4.3).
cran <- c("here", "yaml", "Seurat", "SeuratObject", "Matrix", "dplyr", "ggplot2", "ggrepel",
          "patchwork", "babelgene", "BiocManager")
install.packages(setdiff(cran, rownames(installed.packages())))
BiocManager::install(c("edgeR", "limma", "celda", "clusterProfiler", "org.Mm.eg.db"), update = FALSE)
