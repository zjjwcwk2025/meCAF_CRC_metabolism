# ==============================================================================
# 04e_Plot_All_Figures_V3_Ultimate.R
# All-in-One: Main Figures, Supp Figures AND Supplementary Marker Tables
# Fixes: Strict Global Color Synchronization (Fill, Border, Lines, Gradients)
# ==============================================================================
Sys.setenv(LANGUAGE = "en")
options(stringsAsFactors = FALSE)

suppressMessages({
  library(Seurat)
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(enrichplot)
  library(monocle)
  library(igraph)
})

# ==============================================================================
# 1. SETUP & STRICT GLOBAL COLOR THEME (Nature Style)
# ==============================================================================
dir_out <- "Results/Plots/Final_Figures_V3_Ultimate/"
dir_data <- "Results/Data/"
if (!dir.exists(dir_out)) dir.create(dir_out, recursive = TRUE)

file_phase1_rds   <- paste0(dir_data, "04_Stromal_Unannotated_Phase1.rds")
file_purified_rds <- paste0(dir_data, "04b_CAF_Purified_Annotated.rds")
file_gsea_rds     <- paste0(dir_data, "05_CAF_GSEA_Results.rds")
file_monocle_rds  <- paste0(dir_data, "06_CAF_Monocle_Finished.rds")
file_markers_rds  <- paste0(dir_data, "09_CAF_All_Markers.rds") 

# 1.1 亚群专属颜色 (绑定生命周期)
caf_colors <- c(
  "PI16+ Normal Fibroblasts" = "#4DBBD5",  # Nature蓝 (正常)
  "CTHRC1+ Malignant CAFs"   = "#E64B35",  # Nature红 (恶性)
  "F3+ Myofibroblasts"       = "#00A087",  # Nature绿
  "GREM1+ Fibroblasts"       = "#3C5488",  # 深海蓝
  "C7+ Fibroblasts"          = "#F39B7F",  # 珊瑚橘
  "WT1+ Mesothelial"         = "#8491B4"   # 浅灰蓝
)

# 1.2 组织来源专属颜色 (严格与亚群属性对应：肿瘤对应红，正常对应蓝)
tissue_colors <- c(
  "Tumor"           = "#E64B35",  
  "Normal"          = "#4DBBD5",  
  "Border/Adjacent" = "#00A087",  
  "Unknown"         = "grey90"
)

# 1.3 顶刊文字与排版主题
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
# 2. SUPPLEMENTARY FIGURES (QC & Unannotated UMAP)
# ==============================================================================
if (file.exists(file_phase1_rds)) {
  cat(">>> Generating Supp Figures...\n")
  stromal_obj <- readRDS(file_phase1_rds)
  
  qc_feats <- intersect(c("nFeature_RNA", "nCount_RNA", "percent.mt"), colnames(stromal_obj@meta.data))
  if (length(qc_feats) > 0) {
    p_qc <- VlnPlot(stromal_obj, features = qc_feats, ncol = length(qc_feats), pt.size = 0) + 
      theme(axis.text.x = element_blank(), axis.ticks.x = element_blank()) + 
      NoLegend() # 强制清理冗余图例
    ggsave(paste0(dir_out, "Supp_FigS1_QC_Violin.pdf"), p_qc, width = 8, height = 5, useDingbats = FALSE)
  }
  
  Idents(stromal_obj) <- "seurat_clusters"
  p_s2 <- DimPlot(stromal_obj, reduction = "umap", label = TRUE) + 
    theme_cns + ggtitle("Unannotated Stromal Clusters (UMAP)") + 
    NoLegend() # 强制清理冗余图例
  ggsave(paste0(dir_out, "Supp_FigS2_Unannotated_UMAP.pdf"), p_s2, width = 6, height = 5, useDingbats = FALSE)
  rm(stromal_obj)
}

# ==============================================================================
# 3. MAIN FIGURES (Strict Color Mapping)
# ==============================================================================
if (file.exists(file_purified_rds)) {
  cat(">>> Loading Purified Data for Main Figures...\n")
  caf_obj <- readRDS(file_purified_rds)
  DefaultAssay(caf_obj) <- "RNA"
  Idents(caf_obj) <- "CAF_Subtype"
  
  # Fig 2A: UMAP (颜色同步)
  p2A <- DimPlot(caf_obj, reduction = "umap", label = TRUE, label.size = 4, 
                 repel = TRUE, pt.size = 0.8) + 
    scale_color_manual(values = caf_colors) +
    theme_cns + 
    theme(legend.position = "right", 
          plot.margin = margin(10, 40, 10, 10)) + 
    ggtitle("Purified CAF Subtypes")
  ggsave(paste0(dir_out, "Main_Fig2A_CAF_UMAP.pdf"), p2A, width = 8.5, height = 5, useDingbats = FALSE)
  
  # Fig 2C: DotPlot (颜色同步：灰 -> Nature蓝 -> Nature红)
  target_markers <- c("PI16", "DPT", "MMP11", "CTHRC1", "POSTN", "F3", "GREM1", "C7", "WT1")
  valid_markers <- intersect(target_markers, rownames(caf_obj))
  if (length(valid_markers) > 0) {
    p2C <- DotPlot(caf_obj, features = valid_markers, group.by = "CAF_Subtype") +
      theme_cns +
      theme(axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1, face = "italic"),
            axis.text.y = element_text(face = "bold")) +
      scale_color_gradientn(colors = c("grey90", "#4DBBD5", "#E64B35")) + # 完美呼应全局色系
      labs(x = "Marker Genes", y = "", title = "Core Marker Expression")
    ggsave(paste0(dir_out, "Main_Fig2C_Marker_DotPlot.pdf"), p2C, width = 7, height = 5, useDingbats = FALSE)
  }
  
  # Fig 2D: Tissue Distribution (颜色同步：严格调用顶层组织色)
  prop_df <- caf_obj@meta.data %>%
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
  
  p2D <- ggplot(prop_df, aes(x = CAF_Subtype, y = Proportion, fill = Broad_Tissue)) +
    geom_bar(stat = "identity", position = "fill", color = "black", linewidth = 0.4) +
    theme_cns +
    theme(axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1, size = 10)) + 
    scale_fill_manual(values = tissue_colors) + # 严格呼应顶层定义
    scale_y_continuous(labels = scales::percent, expand = c(0, 0)) + 
    labs(x = "", y = "Proportion of Cells", fill = "Origin", title = "Tissue Distribution")
  ggsave(paste0(dir_out, "Main_Fig2D_Tissue_Distribution.pdf"), p2D, width = 6.5, height = 5, useDingbats = FALSE)
  
  # Fig 2F: ECM Violin (颜色同步：填充色和边框线全部锁定)
  ecm_genes <- intersect(c("POSTN", "MMP11", "TGFB1", "CTHRC1"), rownames(caf_obj))
  if (length(ecm_genes) > 0) {
    p2F <- VlnPlot(caf_obj, features = ecm_genes, pt.size = 0, ncol = 4) & 
      scale_fill_manual(values = caf_colors) &   # 锁定填充色
      scale_color_manual(values = caf_colors) &  # 锁定外边框线颜色 (杜绝彩虹边框)
      theme_cns &  
      theme(
        legend.position = "none",  
        plot.margin = margin(t = 10, r = 10, b = 10, l = 40), 
        axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1, size = 11, color = "black"),
        axis.title.x = element_blank()
      )
    
    ggsave(paste0(dir_out, "Main_Fig2F_ECM_Violin.pdf"), p2F, width = 12, height = 4.5, useDingbats = FALSE)
  }
  
  # Export Tables
  if (file.exists(file_markers_rds)) {
    caf_markers <- readRDS(file_markers_rds)
  } else {
    cat(">>> Calculating All Markers...\n")
    caf_markers <- FindAllMarkers(caf_obj, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25)
    saveRDS(caf_markers, file_markers_rds)
  }
  caf_top10 <- caf_markers %>% group_by(cluster) %>% top_n(n = 10, wt = avg_log2FC)
  write.csv(caf_markers, paste0(dir_out, "Table_S1_Stromal_All_Markers.csv"), row.names = FALSE)
  write.csv(caf_top10,   paste0(dir_out, "Table_S2_Stromal_Top10_Markers.csv"), row.names = FALSE)
  
  rm(caf_obj) 
}

# ==============================================================================
# 4. GSEA PLOTS (Strict Color Mapping)
# ==============================================================================
if (file.exists(file_gsea_rds)) {
  cat(">>> Generating GSEA Plots...\n")
  gsea_res <- readRDS(file_gsea_rds)
  
  if ("HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION" %in% gsea_res$ID) {
    # 颜色同步：将 GSEA 默认的绿色线强制改为与恶性 CAF 相同的 Nature 红
    p2G <- gseaplot2(gsea_res, "HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION", 
                     title = "EMT Pathway", color = "#E64B35") 
    ggsave(paste0(dir_out, "Main_Fig2G_GSEA_EMT.pdf"), p2G, width = 6, height = 4.5, useDingbats = FALSE)
  }
  if ("HALLMARK_ANGIOGENESIS" %in% gsea_res$ID) {
    pS3 <- gseaplot2(gsea_res, "HALLMARK_ANGIOGENESIS", 
                     title = "Angiogenesis Pathway", color = "#E64B35")
    ggsave(paste0(dir_out, "Supp_FigS3_GSEA_Angiogenesis.pdf"), pS3, width = 6, height = 4.5, useDingbats = FALSE)
  }
  rm(gsea_res)
}

# ==============================================================================
# 5. TRAJECTORY PLOTS
# ==============================================================================
if (file.exists(file_monocle_rds)) {
  cat(">>> Generating Trajectory Plots...\n")
  cds <- readRDS(file_monocle_rds)
  
  cell_coords <- as.data.frame(t(reducedDimS(cds)))
  colnames(cell_coords) <- c("x", "y")
  cell_coords$CAF_Subtype <- pData(cds)$CAF_Subtype
  cell_coords$Pseudotime <- pData(cds)$Pseudotime
  
  pp_coords <- as.data.frame(t(reducedDimK(cds)))
  colnames(pp_coords) <- c("x", "y")
  pp_coords$name <- rownames(pp_coords)
  
  mst <- minSpanningTree(cds)
  edges <- igraph::as_data_frame(mst)
  edges$from_x <- pp_coords[edges$from, "x"]
  edges$from_y <- pp_coords[edges$from, "y"]
  edges$to_x <- pp_coords[edges$to, "x"]
  edges$to_y <- pp_coords[edges$to, "y"]
  
  # Fig 2H: Trajectory Subtype (颜色同步)
  p2H_sub <- ggplot(cell_coords, aes(x, y)) +
    geom_point(aes(color = CAF_Subtype), size = 1.0, alpha = 0.8) +
    geom_segment(data = edges, aes(x = from_x, y = from_y, xend = to_x, yend = to_y), 
                 color = "black", linewidth = 0.8) +
    theme_cns + 
    scale_color_manual(values = caf_colors) + # 完美呼应全局
    labs(x = "Component 1", y = "Component 2", title = "CAF Trajectory (Subtype)")
  ggsave(paste0(dir_out, "Main_Fig2H_Trajectory_Subtype.pdf"), p2H_sub, width = 8, height = 5, useDingbats = FALSE)
  
  p2H_time <- ggplot(cell_coords, aes(x, y)) +
    geom_point(aes(color = Pseudotime), size = 1.0, alpha = 0.8) +
    geom_segment(data = edges, aes(x = from_x, y = from_y, xend = to_x, yend = to_y), 
                 color = "black", linewidth = 0.8) +
    theme_cns + 
    scale_color_viridis_c(option = "plasma") + 
    labs(x = "Component 1", y = "Component 2", title = "CAF Trajectory (Pseudotime)")
  ggsave(paste0(dir_out, "Main_Fig2H_Trajectory_Time.pdf"), p2H_time, width = 7, height = 5, useDingbats = FALSE)
}

cat("\n================================================================\n")
cat(">>> BINGO! ALL FIGURES ARE EXPORTED WITH STRICT COLOR SYNCHRONIZATION!\n")
cat("================================================================\n")