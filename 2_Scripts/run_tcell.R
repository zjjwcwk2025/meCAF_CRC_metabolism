# ===================================================================
# CRC Project: T Cell Sub-clustering Analysis
# ===================================================================

# 1. 载入核心包
library(Seurat)
library(dplyr)
library(harmony)
library(ggplot2)
library(patchwork)

# 设置工作目录并读取我们昨天历经千辛万苦跑出来的最终图谱
# (请确保您的 RStudio 当前工作目录包含该 RDS 文件)
message(">>> Loading the full CRC Atlas...")
scRNA <- readRDS("CRC_Final_Atlas.rds")

# 2. 提取并清理 T 细胞对象
message(">>> Subsetting T cells...")
t_obj <- subset(scRNA, subset = Fine_Annotation == "T cells")
DefaultAssay(t_obj) <- "RNA"
t_obj <- JoinLayers(t_obj)

# 为了节省内存，提取完后可以把大图谱从内存中删掉
rm(scRNA); gc()

# 3. 重新进行降维与批次矫正（针对 T 细胞内部特征重新建模）
message(">>> Running Normalization and PCA for T cells...")
t_obj <- NormalizeData(t_obj) %>% 
  FindVariableFeatures(selection.method = "vst", nfeatures = 2000) %>% 
  ScaleData() %>% 
  RunPCA(verbose = FALSE)

# 使用 Harmony 抹平两个数据集（GSE132465 和 GSE144735）在 T 细胞上的批次效应
message(">>> Running Harmony integration...")
t_obj <- RunHarmony(t_obj, group.by.vars = "orig.ident", assay.use = "RNA")

# 4. 重新聚类和 UMAP
# (由于 T 细胞亚群非常精细，我们将 resolution 稍微调高到 0.5)
message(">>> Clustering and UMAP...")
t_obj <- FindNeighbors(t_obj, reduction = "harmony", dims = 1:20) %>% 
  FindClusters(resolution = 0.5) %>% 
  RunUMAP(reduction = "harmony", dims = 1:20)

# 保存这个 T 细胞专属图谱，以后分析 T 细胞就只读这个小文件，速度极快！
saveRDS(t_obj, "CRC_T_cells_Subclustered.rds")

# ===================================================================
# 5. 绘制 Marker 气泡图 (鉴定 Treg 和 耗竭 T)
# ===================================================================
message(">>> Generating Marker DotPlot...")

# 我们精选了最经典的亚群标志物
features_to_check <- c(
  "CD3D", "CD8A", "CD4",                  # T细胞基础分群
  "FOXP3", "IL2RA",                       # Treg 专属
  "GZMB", "PRF1", "IFNG",                 # 效应细胞毒性 T (Teff)
  "HAVCR2", "TIGIT", "CTLA4", "PDCD1",    # 耗竭性 T 细胞 (Exhausted T)
  "TCF7", "SELL"                          # 幼稚/记忆 T (Naive/Memory)
)

# 确保基因在矩阵中存在
valid_features <- intersect(features_to_check, rownames(t_obj))

p_dot <- DotPlot(t_obj, features = valid_features, group.by = "seurat_clusters") + 
  theme_classic() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),
        panel.border = element_rect(color = "black", fill = NA, size = 1)) +
  scale_color_gradientn(colors = c("lightgrey", "blue", "darkblue")) +
  labs(title = "T Cell Subcluster Markers", x = "Marker Genes", y = "Seurat Clusters")

# 顺手把 UMAP 图也画出来
p_umap <- DimPlot(t_obj, reduction = "umap", group.by = "seurat_clusters", label = TRUE, pt.size = 0.5) +
  theme_classic() +
  labs(title = "T Cell Subclusters UMAP")

# 将两张图拼在一起并保存
p_final <- p_umap + p_dot + plot_layout(widths = c(1, 1.5))
ggsave("Figure3_T_cell_Subclusters_Identify.pdf", p_final, width = 14, height = 6)

message(">>> All done! Please check Figure3_T_cell_Subclusters_Identify.pdf")