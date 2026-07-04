# ==============================================================================
# 04_CAF_Trajectory_Phase2_CNS.R
# Feature: Auto-Checkpoints & CNS-Standard Publication Figures
# ==============================================================================
Sys.setenv(LANGUAGE = "en")
options(stringsAsFactors = FALSE)

suppressMessages({
  library(Seurat)
  library(dplyr)
  library(ggplot2)
  library(clusterProfiler)
  library(enrichplot)
  library(monocle) 
})

# ==============================================================================
# DIRECTORIES & CHECKPOINTS SETUP
# ==============================================================================
dir_fig2 <- "Results/Plots/Figure_2/"
dir_data <- "Results/Data/"
if (!dir.exists(dir_fig2)) dir.create(dir_fig2, recursive = TRUE)
if (!dir.exists(dir_data)) dir.create(dir_data, recursive = TRUE)

# Checkpoint Registry
file_phase1_rds   <- paste0(dir_data, "04_Stromal_Unannotated_Phase1.rds")
file_purified_rds <- paste0(dir_data, "04b_CAF_Purified_Annotated.rds")
file_gsea_rds     <- paste0(dir_data, "05_CAF_GSEA_Results.rds")
file_monocle_rds  <- paste0(dir_data, "06_CAF_Monocle_Finished.rds")
gmt_file          <- paste0(dir_data, "h.all.symbols.gmt")

# CNS Plotting Theme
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
# STEP 2: CNS-STANDARD EXPERT ANNOTATION & PURIFICATION
# ==============================================================================
if (file.exists(file_purified_rds)) {
  cat(">>> [Checkpoint] Loading purified and annotated CAF object...\n")
  caf_obj <- readRDS(file_purified_rds)
} else {
  cat(">>> Step 2: Applying PI's Expert Dictionary and Purifying CAFs...\n")
  stromal_obj <- readRDS(file_phase1_rds)
  Idents(stromal_obj) <- "seurat_clusters"
  
  cluster_annotation_map <- c(
    "1" = "PI16+ Normal Fibroblasts",     
    "5" = "CTHRC1+ Malignant CAFs",       
    "10" = "F3+ Myofibroblasts",          
    "13" = "GREM1+ Fibroblasts",          
    "6" = "C7+ Fibroblasts",              
    "7" = "WT1+ Mesothelial"              
  )
  
  caf_obj <- subset(stromal_obj, idents = names(cluster_annotation_map))
  
  new_idents <- as.character(Idents(caf_obj))
  for (clust_num in names(cluster_annotation_map)) {
    new_idents[new_idents == clust_num] <- cluster_annotation_map[clust_num]
  }
  caf_obj$CAF_Subtype <- new_idents
  Idents(caf_obj) <- "CAF_Subtype"
  
  saveRDS(caf_obj, file_purified_rds)
  cat(">>> [Saved] Purified object checkpoint created.\n")
}

# --- Plotting UMAP & Violin (CNS Standards) ---
cat(">>> Generating publication-ready UMAP and ECM Violin plots...\n")
p2A <- DimPlot(caf_obj, reduction = "umap", label = TRUE, repel = TRUE) + 
  theme_cns + ggtitle("Purified CAF Subtypes")
ggsave(paste0(dir_fig2, "Fig2A_CAF_UMAP.pdf"), p2A, width = 7, height = 5, useDingbats = FALSE, dpi = 300)

ecm_genes <- c("POSTN", "MMP11", "TGFB1", "CTHRC1")
p2F <- VlnPlot(caf_obj, features = ecm_genes, pt.size = 0, ncol = 4)
ggsave(paste0(dir_fig2, "Fig2F_ECM_Violin.pdf"), p2F, width = 10, height = 4, useDingbats = FALSE, dpi = 300)

# ==============================================================================
# STEP 3: GSEA ANALYSIS (Local Offline Mode)
# ==============================================================================
if (file.exists(file_gsea_rds)) {
  cat(">>> [Checkpoint] Loading existing GSEA results...\n")
  gsea_res <- readRDS(file_gsea_rds)
} else {
  cat(">>> Step 3: Running GSEA using LOCAL database...\n")
  deg_all <- FindMarkers(caf_obj, ident.1 = "CTHRC1+ Malignant CAFs", logfc.threshold = 0, min.pct = 0.1)
  gene_list <- sort(setNames(deg_all$avg_log2FC, rownames(deg_all)), decreasing = TRUE)
  
  m_df <- clusterProfiler::read.gmt(gmt_file)
  gsea_res <- GSEA(gene_list, TERM2GENE = m_df, pvalueCutoff = 0.05, verbose = FALSE)
  saveRDS(gsea_res, file_gsea_rds)
  cat(">>> [Saved] GSEA results checkpoint created.\n")
}

# --- Plotting GSEA (CNS Standards) ---
cat(">>> Outputting GSEA Plots...\n")
if ("HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION" %in% gsea_res$ID) {
  p_emt <- gseaplot2(gsea_res, "HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION")
  ggsave(paste0(dir_fig2, "Fig2G_GSEA_EMT.pdf"), p_emt, width = 6, height = 4.5, useDingbats = FALSE)
}
if ("HALLMARK_ANGIOGENESIS" %in% gsea_res$ID) {
  p_angio <- gseaplot2(gsea_res, "HALLMARK_ANGIOGENESIS")
  ggsave(paste0(dir_fig2, "Fig2G_GSEA_Angiogenesis.pdf"), p_angio, width = 6, height = 4.5, useDingbats = FALSE)
}

# ==============================================================================
# STEP 4: MONOCLE 2 TRAJECTORY
# ==============================================================================
if (file.exists(file_monocle_rds)) {
  cat(">>> [Checkpoint] Loading existing Monocle trajectory...\n")
  cds <- readRDS(file_monocle_rds)
} else {
  cat(">>> Step 4: Running Monocle 2 Trajectory (Takes 20-40 mins)...\n")
  counts_matrix <- LayerData(caf_obj, assay = "RNA", layer = "counts")
  pd <- new("AnnotatedDataFrame", data = caf_obj@meta.data)
  fd <- new("AnnotatedDataFrame", data = data.frame(gene_short_name = rownames(counts_matrix), row.names = rownames(counts_matrix)))
  
  cds <- newCellDataSet(counts_matrix, phenoData = pd, featureData = fd, expressionFamily = negbinomial.size())
  cds <- estimateSizeFactors(cds)
  
  var_genes <- VariableFeatures(caf_obj)
  cds <- setOrderingFilter(cds, var_genes)
  
  cat(">>> Starting DDRTree dimension reduction...\n")
  cds <- reduceDimension(cds, max_components = 2, method = 'DDRTree')
  cds <- orderCells(cds)
  
  saveRDS(cds, file_monocle_rds)
  cat(">>> [Saved] Monocle trajectory checkpoint created.\n")
}

# --- Plotting Trajectory (CNS Standards) ---
cat(">>> Generating high-resolution Trajectory maps...\n")
p_traj_subtype <- plot_cell_trajectory(cds, color_by = "CAF_Subtype") + 
  theme_cns + theme(legend.position = "right") + scale_color_brewer(palette = "Set1")
ggsave(paste0(dir_fig2, "Fig2H_Trajectory_Subtype.pdf"), p_traj_subtype, width = 7, height = 5, useDingbats = FALSE, dpi = 300)

p_traj_time <- plot_cell_trajectory(cds, color_by = "Pseudotime") + 
  theme_cns + scale_color_viridis_c(option = "plasma")
ggsave(paste0(dir_fig2, "Fig2H_Trajectory_Time.pdf"), p_traj_time, width = 6, height = 5, useDingbats = FALSE, dpi = 300)

# Final full archive
saveRDS(caf_obj, paste0(dir_data, "07_CAF_Final_Purified.rds"))
cat("\n================================================================\n")
cat(">>> ALL DONE! CNS-Standard PDFs and Checkpoints are secured.\n")
cat("================================================================\n")