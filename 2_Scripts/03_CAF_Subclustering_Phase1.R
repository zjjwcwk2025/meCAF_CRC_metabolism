# ==============================================================================
# 03_CAF_Subclustering_Phase1.R
# Rigorous Literature Replication: Subclustering (UMAP) and Marker Extraction
# Feature: Seurat v5 Fix included, stops after marker generation for PI review.
# ==============================================================================
Sys.setenv(LANGUAGE = "en")
options(stringsAsFactors = FALSE)

suppressMessages({
  library(Seurat)
  library(harmony)
  library(dplyr)
  library(ggplot2)
})

# Create directories
dir_fig2 <- "Results/Plots/Figure_2/"
dir_data <- "Results/Data/"
if (!dir.exists(dir_fig2)) dir.create(dir_fig2, recursive = TRUE)
if (!dir.exists(dir_data)) dir.create(dir_data, recursive = TRUE)

cat(">>> Step 1: Loading data and extracting Stromal cells...\n")
crc_seurat <- readRDS(paste0(dir_data, "03_Final_CRC_Atlas_Annotated.rds"))

# Extract only stromal cells for fine-grained subclustering
stromal_obj <- subset(crc_seurat, idents = "Stromal cells")
DefaultAssay(stromal_obj) <- "RNA"

cat(">>> Step 2: Re-processing Stromal microenvironment (UMAP pipeline)...\n")
stromal_obj <- NormalizeData(stromal_obj, verbose = FALSE) %>%
  FindVariableFeatures(nfeatures = 2000, verbose = FALSE) %>%
  ScaleData(verbose = FALSE) %>%
  RunPCA(verbose = FALSE)

# Harmony integration
stromal_obj <- RunHarmony(stromal_obj, group.by.vars = "orig.ident")

# Changed from tSNE to UMAP for consistency with Figure 1
stromal_obj <- RunUMAP(stromal_obj, reduction = "harmony", dims = 1:20)
stromal_obj <- FindNeighbors(stromal_obj, reduction = "harmony", dims = 1:20)

# Set resolution to 0.6 to capture fine subtypes
stromal_obj <- FindClusters(stromal_obj, resolution = 0.6) 

# Output basic unannotated UMAP map
p2A_unannotated <- DimPlot(stromal_obj, reduction = "umap", label = TRUE) + 
  theme_bw() + ggtitle("Unannotated Stromal Clusters (UMAP)")
ggsave(paste0(dir_fig2, "Fig2A_Stromal_Clusters_Unannotated_UMAP.pdf"), p2A_unannotated, width = 7, height = 6)

# ==============================================================================
# SEURAT V5 CRITICAL FIX: Join layers before FindAllMarkers
# ==============================================================================
cat(">>> Applying Seurat v5 fix: Joining data layers...\n")
stromal_obj <- JoinLayers(stromal_obj)

cat(">>> Step 3: Calculating rigorous markers for EVERY cluster (may take a few minutes)...\n")
Idents(stromal_obj) <- "seurat_clusters"
stromal_markers <- FindAllMarkers(stromal_obj, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25)
top10_stromal <- stromal_markers %>% group_by(cluster) %>% top_n(n = 10, wt = avg_log2FC)

# Save the objective results
write.csv(stromal_markers, paste0(dir_fig2, "Table_Stromal_All_Markers.csv"), row.names = FALSE)
write.csv(top10_stromal, paste0(dir_fig2, "Table_Stromal_Top10_Markers.csv"), row.names = FALSE)

cat(">>> Step 4: Saving unannotated Seurat object checkpoint...\n")
saveRDS(stromal_obj, paste0(dir_data, "04_Stromal_Unannotated_Phase1.rds"))

cat("\n====================================================================\n")
cat(">>> PHASE 1 COMPLETE! <<<\n")
cat("ACTION REQUIRED FROM PI: \n")
cat("1. Please download and open 'Table_Stromal_Top10_Markers.csv'.\n")
cat("2. Identify the biological meaning of each cluster (0, 1, 2...).\n")
cat("3. Look specifically for CTHRC1+, DPT+, and F3+ enriched clusters.\n")
cat("====================================================================\n")