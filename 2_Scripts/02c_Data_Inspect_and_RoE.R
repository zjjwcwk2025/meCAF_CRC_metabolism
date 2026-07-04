# ==============================================================================
# 02c_Data_Inspect_and_RoE.R
# 
# ==============================================================================
Sys.setenv(LANGUAGE = "en")
options(stringsAsFactors = FALSE)

suppressMessages({
  library(Seurat)
  library(ComplexHeatmap)
  library(circlize)
})


crc_seurat <- readRDS("Results/Data/03_Final_CRC_Atlas_Annotated.rds")



raw_table <- table(crc_seurat$Celltype, crc_seurat$Class)
print(raw_table)


cell_types <- rownames(raw_table)
tissue_classes <- colnames(raw_table)

pure_matrix <- matrix(as.numeric(raw_table), 
                      nrow = length(cell_types), 
                      ncol = length(tissue_classes))
rownames(pure_matrix) <- cell_types
colnames(pure_matrix) <- tissue_classes


print(pure_matrix)


ROIE <- function(cross_mat){
  rowsum.matrix <- matrix(0, nrow = nrow(cross_mat), ncol = ncol(cross_mat))
  rowsum.matrix[,1] <- rowSums(cross_mat)
  colsum.matrix <- matrix(0, nrow = ncol(cross_mat), ncol = ncol(cross_mat))
  colsum.matrix[1,] <- colSums(cross_mat)
  allsum <- sum(cross_mat)
  
  roie <- cross_mat / (rowsum.matrix %*% colsum.matrix / allsum)
  return(roie)
}

roe_matrix_clean <- ROIE(pure_matrix)

print(roe_matrix_clean)


col_fun <- colorRamp2(c(0, 1, 1.5, 2), c("#fffde7", "#ffe0b2","#ff9800", "#e65100"))

pdf("Results/Plots/Figure_1E_Advance_RoE_Heatmap_SuperFix.pdf", width = 5, height = 4.5)
ht <- Heatmap(
  roe_matrix_clean,
  col = col_fun,
  cluster_rows = TRUE,
  cluster_columns = FALSE, 
  clustering_distance_rows = "euclidean",
  clustering_method_rows = "ward.D",
  cell_fun = function(j, i, x, y, width, height, fill) {
    grid.text(sprintf("%.2f", roe_matrix_clean[i, j]), x, y, gp = gpar(fontsize = 10))
  },
  name = "Ro/e",
  row_title = "Cell Type",
  column_title = "Tissue Class"
)
draw(ht)
dev.off()
