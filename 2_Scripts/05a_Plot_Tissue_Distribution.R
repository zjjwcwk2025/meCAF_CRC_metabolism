# ==============================================================================
# 05a_Plot_Tissue_Distribution.R
# Feature: Reproducing Fig 3A - Tissue Distribution of Epithelial Cells
# ==============================================================================
cat(">>> [Step 1/4] Loading Seurat and plotting dependencies...\n")
suppressMessages({
  library(Seurat)
  library(ggplot2)
  library(dplyr)
  library(patchwork)
})

# 专属归档目录
dir_out <- "Results/Plots/Figure 3/"
dir_data <- "Results/Data/"
dir.create(dir_out, recursive = TRUE, showWarnings = FALSE)

atlas_path <- paste0(dir_data, "03_Final_CRC_Atlas_Annotated.rds")
if(!file.exists(atlas_path)) stop("!! FATAL ERROR: Full Atlas object not found.")

cat(">>> [Step 2/4] Loading Full CRC Atlas...\n")
atlas <- readRDS(atlas_path)
meta <- atlas@meta.data

# 1. 自动提取上皮细胞 (Epithelial)
cat(">> Auto-detecting Epithelial cells...\n")
celltype_col <- NULL
for(col in colnames(meta)) {
  if(any(grepl("Epithelial|Epi", as.character(meta[[col]]), ignore.case=TRUE))) {
    celltype_col <- col; break
  }
}
if(is.null(celltype_col)) stop("!! ERROR: Cannot find CellType column containing 'Epithelial'.")

epi_cells <- rownames(meta)[grepl("Epithelial|Epi", as.character(meta[[celltype_col]]), ignore.case = TRUE)]
epi_obj <- subset(atlas, cells = epi_cells)
cat(sprintf(">> Extracted %d Epithelial cells successfully.\n", length(epi_cells)))

# 2. 自动提取组织来源 (Normal, Border, Tumor)
cat(">> Auto-detecting Tissue origin column...\n")
tissue_col <- NULL
for(col in colnames(meta)) {
  vals <- tolower(as.character(meta[[col]]))
  if(any(grepl("tumor|normal|border|paratumor", vals))) {
    tissue_col <- col; break
  }
}
if(is.null(tissue_col)) {
  cat(">> [Warning] Could not auto-detect tissue column. Defaulting to 'orig.ident'.\n")
  tissue_col <- "orig.ident"
} else {
  cat(sprintf(">> Tissue column detected: [%s]\n", tissue_col))
}

# 统一经典的配色方案
tissue_colors <- c("Normal" = "#1B9E77", "Border" = "#7570B3", "Paratumor" = "#7570B3", "Tumor" = "#D95F02")

cat(">>> [Step 3/4] Rendering the Tissue Distribution Plot...\n")
p1 <- DimPlot(epi_obj, reduction = "umap", group.by = tissue_col, pt.size = 0.5, alpha = 0.8) +
  scale_color_manual(values = tissue_colors, na.value = "grey50") +
  theme_classic(base_size = 15) +
  labs(title = "Epithelial Cells by Tissue Origin", color = "Class") +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold"),
    axis.line = element_blank(),
    axis.text = element_blank(),
    axis.ticks = element_blank(),
    panel.border = element_rect(colour = "black", fill=NA, linewidth=1.2)
  )

cat(sprintf(">>> [Step 4/4] Saving high-resolution PDF to %s...\n", dir_out))
ggsave(paste0(dir_out, "Fig3A_Epi_Tissue_Distribution.pdf"), plot = p1, width = 7, height = 6)

rm(atlas); rm(epi_obj); gc()
cat(">>> SUCCESS! Figure 3A replication completed and saved to specific folder.\n")