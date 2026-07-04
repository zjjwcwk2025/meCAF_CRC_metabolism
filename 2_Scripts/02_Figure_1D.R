# ==============================================================================
# 02_Figure_1D.R
# Full Panel Nebulosa Density Plot (Pure English Version)
# ==============================================================================
Sys.setenv(LANGUAGE = "en")
options(stringsAsFactors = FALSE)

suppressMessages({
  library(Seurat)
  library(Nebulosa)
  library(ggplot2)
})

cat(">>> 1. Loading Seurat object...\n")
crc_seurat <- readRDS("Results/Data/03_Final_CRC_Atlas_Annotated.rds")

# 7 core markers
full_markers <- c("EPCAM", "COL1A1", "CD3D", "LYZ", "CD79A", "MZB1", "CPA3")

cat(">>> 2. Plotting full Nebulosa density panel (may take a few minutes)...\n")
p_density_full <- plot_density(crc_seurat, full_markers, reduction = "umap", joint = FALSE, pal = "magma")

cat(">>> 3. Saving high-resolution PDF...\n")
ggsave("Results/Plots/Figure_1D_Nebulosa_Density_Full.pdf", plot = p_density_full, width = 16, height = 12)

cat(">>> DONE! Full panel saved successfully.\n")