# ==============================================================================
# 02d_Fix_BarPlot.R
# Regenerate Cell Proportion BarPlot using REAL 'Class' metadata
# ==============================================================================
Sys.setenv(LANGUAGE = "en")
options(stringsAsFactors = FALSE)

suppressMessages({
  library(Seurat)
  library(ggplot2)
  library(dplyr)
})

cat("\n>>> 1. Loading Seurat object...\n")
crc_seurat <- readRDS("Results/Data/03_Final_CRC_Atlas_Annotated.rds")

cat("\n>>> 2. Generating real cell proportion plot...\n")
# Extract meta.data
plot_data <- crc_seurat@meta.data

# Ensure we use the real biological column 'Class'
if("Class" %in% colnames(plot_data)) {
  
  # Create the BarPlot
  p_bar <- ggplot(plot_data, aes(x = Class, fill = Celltype)) +
    geom_bar(position = "fill", color = "black", linewidth = 0.2) +
    theme_classic() +
    scale_fill_brewer(palette = "Set3") +
    labs(x = "Real Tissue Class", y = "Cell Proportion", fill = "Cell Type") +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1, size = 12, color = "black"),
      axis.text.y = element_text(size = 12, color = "black"),
      axis.title = element_text(size = 14, face = "bold"),
      legend.text = element_text(size = 11)
    )
  
  # Save the fixed plot
  ggsave("Results/Plots/Figure_1E_BarPlot_Fixed.pdf", plot = p_bar, width = 6, height = 7)
  cat("\n>>> DONE! Real BarPlot saved as Figure_1E_BarPlot_Fixed.pdf \n")
  
} else {
  cat("\n>>> ERROR: 'Class' column not found in metadata!\n")
}