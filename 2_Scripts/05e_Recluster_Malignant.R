# ==============================================================================
# 05e_Recluster_Malignant.R
# Feature: Reproducing Fig 3D - Re-clustering of Malignant Epithelial Cells
# ==============================================================================
cat(">>> [Step 1/4] Loading Dependencies...\n")
suppressMessages({
  library(Seurat)
  library(ggplot2)
  library(dplyr)
})

dir_data <- "Results/Data/"
dir_out <- "Results/Plots/Figure 3/"
dir.create(dir_out, recursive = TRUE, showWarnings = FALSE)

cat(">>> [Step 2/4] Loading Atlas and Isolating Malignant Cells...\n")
atlas <- readRDS(paste0(dir_data, "03_Final_CRC_Atlas_Annotated.rds"))
meta <- atlas@meta.data

# 【核心重构】基于探明的真实 Metadata，直接使用绝对等于 (==) 进行提取，零误差！
malignant_cells <- rownames(meta)[meta$Cell_type == "Epithelial cells" & meta$Class == "Tumor"]

cat(sprintf(">> Extracted EXACTLY %d Malignant Epithelial cells for re-clustering.\n", length(malignant_cells)))
malig_obj <- subset(atlas, cells = malignant_cells)

cat(">>> [Step 3/4] Re-processing & Re-clustering Malignant Cells...\n")
# 针对恶性细胞群体进行独立的降维聚类 (彻底剥离正常细胞的干扰)
DefaultAssay(malig_obj) <- "RNA"
malig_obj <- FindVariableFeatures(malig_obj, selection.method = "vst", nfeatures = 2000, verbose = FALSE)
malig_obj <- ScaleData(malig_obj, verbose = FALSE)
malig_obj <- RunPCA(malig_obj, npcs = 30, verbose = FALSE)

# 聚类算法 (resolution=0.5，通常能拆解出 5-8 个极具临床研究价值的 EPC 亚群)
malig_obj <- FindNeighbors(malig_obj, dims = 1:20, verbose = FALSE)
malig_obj <- FindClusters(malig_obj, resolution = 0.5, verbose = FALSE)
malig_obj <- RunUMAP(malig_obj, dims = 1:20, verbose = FALSE)

# 重命名亚群，赋予 EPC_0, EPC_1 的编号
malig_obj$Malignant_Subcluster <- paste0("EPC_", as.character(malig_obj@active.ident))
Idents(malig_obj) <- malig_obj$Malignant_Subcluster

# 冻存这个极其珍贵的“纯恶性上皮对象”，后续的生存分析、通讯分析全靠它
saveRDS(malig_obj, paste0(dir_data, "04_Malignant_Epithelial_Only.rds"))

cat(">>> [Step 4/4] Rendering Figure 3D (Malignant Subclusters UMAP)...\n")
# 绘制自定义调色板的霸气 UMAP
p_3d <- DimPlot(malig_obj, reduction = "umap", group.by = "Malignant_Subcluster", 
                label = TRUE, label.size = 5, pt.size = 0.8) +
  theme_classic(base_size = 15) +
  labs(title = "Malignant Epithelial Subclusters") +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"),
        axis.line = element_blank(), axis.text = element_blank(), axis.ticks = element_blank(),
        panel.border = element_rect(colour = "black", fill=NA, linewidth=1.2))

ggsave(paste0(dir_out, "Fig3D_Malignant_Recluster_UMAP.pdf"), plot = p_3d, width = 7, height = 6)

cat(">>> SUCCESS! Figure 3D completed. Malignant object saved.\n")
