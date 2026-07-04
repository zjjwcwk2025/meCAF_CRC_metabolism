# ==============================================================================
# 02_Advanced_Plots_Module8.R
# Advanced CNS-level Plots & Marker Extraction (Standalone script)
# ==============================================================================

Sys.setenv(LANGUAGE = "en")
options(stringsAsFactors = FALSE)

suppressMessages({
  library(Seurat)
  library(dplyr)
  library(ggplot2)
  library(Nebulosa)
  library(ComplexHeatmap)
  library(circlize)
})

dir_plots <- "Results/Plots/"
dir_data <- "Results/Data/"

cat(">>> 1. Loading the final annotated CRC dataset...\n")
crc_seurat <- readRDS(paste0(dir_data, "03_Final_CRC_Atlas_Annotated.rds"))

# ------------------------------------------------------------------------------
# Extension 1: Nebulosa Density Plots
# ------------------------------------------------------------------------------
cat(">>> 2. Plotting Nebulosa Density...\n")
core_markers <- c("EPCAM", "COL1A1", "CD3D", "LYZ")
p_density <- plot_density(crc_seurat, core_markers, reduction = "umap", joint = FALSE, pal = "magma")
ggsave(paste0(dir_plots, "Figure_1D_Nebulosa_Density.pdf"), plot = p_density, width = 12, height = 10)

# ------------------------------------------------------------------------------
# Extension 2: Ro/e Tissue Preference Heatmap
# ------------------------------------------------------------------------------
cat(">>> 3. Calculating Ro/e Matrix & Heatmap...\n")
ROIE <- function(crosstab){
  rowsum.matrix <- matrix(0, nrow = nrow(crosstab), ncol = ncol(crosstab))
  rowsum.matrix[,1] <- rowSums(crosstab)
  colsum.matrix <- matrix(0, nrow = ncol(crosstab), ncol = ncol(crosstab))
  colsum.matrix[1,] <- colSums(crosstab)
  allsum <- sum(crosstab)
  roie <- (crosstab) / (rowsum.matrix %*% colsum.matrix / allsum)
  row.names(roie) <- row.names(crosstab)
  colnames(roie) <- colnames(crosstab)
  return(roie)
}

# 精准匹配：使用真实的列名 'Class'
plot_df <- crc_seurat@meta.data
summary_table <- table(plot_df[, c("Celltype", "Class")])
roe_matrix <- as.data.frame(ROIE(summary_table))

col_fun <- colorRamp2(c(0, 1, 1.5, 2), c("#fffde7", "#ffe0b2","#ff9800", "#e65100"))

pdf(paste0(dir_plots, "Figure_1E_Advance_RoE_Heatmap.pdf"), width = 5, height = 4.5)
Heatmap(
  as.matrix(roe_matrix),
  col = col_fun,
  cluster_rows = TRUE,
  cluster_columns = FALSE, 
  clustering_distance_rows = "euclidean",
  clustering_method_rows = "ward.D",
  cell_fun = function(j, i, x, y, width, height, fill) {
    grid.text(sprintf("%.2f", roe_matrix[i, j]), x, y, gp = gpar(fontsize = 10))
  },
  name = "Ro/e"
)
dev.off()

# ------------------------------------------------------------------------------
# Extension 3: Top 10 Markers per Cluster (MAST Algorithm)
# ------------------------------------------------------------------------------
cat(">>> 4. Running MAST for Differential Expression (Takes 10-20 mins)...\n")
Idents(crc_seurat) <- "Celltype"

# 核心修复：运行 FindMarkers 前先对齐 SCT 模型
crc_seurat <- PrepSCTFindMarkers(crc_seurat)

all_markers <- FindAllMarkers(crc_seurat, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.5, test.use = "MAST")
top10_markers <- all_markers %>% group_by(cluster) %>% top_n(n = 10, wt = avg_log2FC)

write.csv(all_markers, file = paste0(dir_data, "Supplementary_Table_All_Markers.csv"), row.names = FALSE)
write.csv(top10_markers, file = paste0(dir_data, "Supplementary_Table_Top10_Markers.csv"), row.names = FALSE)

cat("\n>>> MODULE 8 COMPLETED SUCCESSFULLY! Plots and CSVs are ready.\n")