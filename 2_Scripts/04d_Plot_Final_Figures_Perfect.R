# ==============================================================================
# 04d_Plot_Final_Figures_Perfect.R
# Full Script: Data Loading + Marker DotPlot + T/N/B Grouped BarPlot
# ==============================================================================
Sys.setenv(LANGUAGE = "en")
options(stringsAsFactors = FALSE)

suppressMessages({
  library(Seurat)
  library(ggplot2)
  library(dplyr)
  library(tidyr)
})

# ==============================================================================
# SETUP & DATA LOADING
# ==============================================================================
dir_fig2 <- "Results/Plots/Figure_2/"
dir_data <- "Results/Data/"
if (!dir.exists(dir_fig2)) dir.create(dir_fig2, recursive = TRUE)


file_caf_rds <- paste0(dir_data, "04b_CAF_Purified_Annotated.rds")

if (!file.exists(file_caf_rds)) {
  stop("FATAL ERROR: Underlying data 04b_CAF_Purified_Annotated.rds not found!")
}

cat(">>> 1. Loading Final Purified CAF Object...\n")
caf_obj <- readRDS(file_caf_rds)
DefaultAssay(caf_obj) <- "RNA"

# CNS Publication Theme
theme_cns <- theme_classic() +
  theme(
    text = element_text(color = "black"),
    axis.text = element_text(size = 11, color = "black"),
    axis.title = element_text(size = 13, face = "bold"),
    legend.title = element_text(size = 12, face = "bold"),
    legend.text = element_text(size = 11),
    plot.title = element_text(size = 14, face = "bold", hjust = 0.5)
  )

# ==============================================================================
# PLOT 1: MARKER DOTPLOT
# ==============================================================================
cat(">>> 2. Generating Marker DotPlot...\n")
target_markers <- c("PI16", "DPT", "MMP11", "CTHRC1", "POSTN", "F3", "GREM1", "C7", "WT1")
valid_markers <- intersect(target_markers, rownames(caf_obj))

if (length(valid_markers) > 0) {
  p_dot <- DotPlot(caf_obj, features = valid_markers, group.by = "CAF_Subtype") +
    theme_cns +
    theme(axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1, face = "italic", color = "black"),
          axis.text.y = element_text(face = "bold", color = "black")) +
    scale_color_gradientn(colors = c("lightgrey", "blue", "red")) +
    labs(x = "Validated Marker Genes", y = "CAF Subtypes", title = "Core Marker Expression")
  
  ggsave(paste0(dir_fig2, "Fig2C_Marker_DotPlot.pdf"), p_dot, width = 7, height = 5, useDingbats = FALSE)
}

# ==============================================================================
# PLOT 2: FIXED TISSUE DISTRIBUTION BARPLOT
# ==============================================================================
cat(">>> 3. Generating Tissue Distribution Barplot (Merged T/N/B)...\n")

meta <- caf_obj@meta.data


prop_df <- meta %>%
  mutate(Broad_Tissue = case_when(
    grepl("-T$", orig.ident) ~ "Tumor",
    grepl("-N$", orig.ident) ~ "Normal",
    grepl("-B$", orig.ident) ~ "Border/Adjacent",
    TRUE ~ "Unknown"
  )) %>%
  group_by(CAF_Subtype, Broad_Tissue) %>%
  summarise(Count = n(), .groups = "drop") %>%
  group_by(CAF_Subtype) %>%
  mutate(Proportion = Count / sum(Count))

#
p_bar <- ggplot(prop_df, aes(x = CAF_Subtype, y = Proportion, fill = Broad_Tissue)) +
  geom_bar(stat = "identity", position = "fill", color = "black", linewidth = 0.5) +
  theme_cns +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1, face = "bold")) +
  scale_fill_manual(values = c("Tumor" = "#D9534F", "Normal" = "#5CB85C", "Border/Adjacent" = "#F0AD4E", "Unknown" = "grey")) +
  scale_y_continuous(labels = scales::percent) +
  labs(x = "", y = "Proportion of Cells", fill = "Tissue Origin", title = "CAF Tissue Distribution")

ggsave(paste0(dir_fig2, "Fig2D_Tissue_Distribution_Fixed.pdf"), p_bar, width = 6.5, height = 5, useDingbats = FALSE)

cat("\n>>> BINGO! Perfect Figure 2C and 2D are generated.\n")