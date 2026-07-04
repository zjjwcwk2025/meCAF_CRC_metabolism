# ==============================================================================
# 05f_Fig3E_CytoTRACE_by_EPC.R
# Feature: Reproducing Fig 3E - CytoTRACE Scores across Malignant Subclusters
# ==============================================================================
cat(">>> [Step 1/4] Loading Dependencies...\n")
suppressMessages({
  library(Seurat)
  library(ggplot2)
  library(dplyr)
  library(ggpubr)
})

dir_data <- "Results/Data/"
dir_out <- "Results/Plots/Figure 3/"
dir.create(dir_out, recursive = TRUE, showWarnings = FALSE)

cat(">>> [Step 2/4] Loading Real Underlying Objects...\n")
# 1. 加载带有 EPC 亚群标签的恶性细胞对象
malig_obj <- readRDS(paste0(dir_data, "04_Malignant_Epithelial_Only.rds"))
# 2. 加载带有干性得分的上皮细胞对象
cyto_obj <- readRDS(paste0(dir_data, "03b_Epi_CytoTRACE_Annotated.rds"))

cat(">>> [Step 3/4] Mapping CytoTRACE Scores to Malignant Subclusters...\n")
# 提取各自真实的 Metadata
meta_malig <- malig_obj@meta.data
meta_cyto <- cyto_obj@meta.data

# 使用 intersect 确保我们只针对同时存在于两个对象中的恶性细胞进行操作，绝对防错
common_cells <- intersect(rownames(meta_malig), rownames(meta_cyto))
cat(sprintf(">> Found %d common malignant cells with CytoTRACE scores.\n", length(common_cells)))

# 将干性得分精准“转移”到恶性亚群画图数据中
plot_data <- data.frame(
  Cell = common_cells,
  Malignant_Subcluster = meta_malig[common_cells, "Malignant_Subcluster"],
  CytoTRACE_Score = meta_cyto[common_cells, "CytoTRACE_Score"]
)

# 清理掉可能存在的 NA 值（防爆装甲）
plot_data <- plot_data[!is.na(plot_data$CytoTRACE_Score) & !is.na(plot_data$Malignant_Subcluster), ]

# 为了让图表更美观，按亚群名称数字顺序排列
plot_data$Malignant_Subcluster <- factor(plot_data$Malignant_Subcluster, 
                                         levels = stringr::str_sort(unique(plot_data$Malignant_Subcluster), numeric = TRUE))

cat(">> Diagnostic - Cell counts per Malignant Subcluster:\n")
print(table(plot_data$Malignant_Subcluster))

cat(">>> [Step 4/4] Rendering Figure 3E (Violin Plot)...\n")
# 绘制 EPC 亚群的干性得分小提琴图
p_3e <- ggplot(plot_data, aes(x = Malignant_Subcluster, y = CytoTRACE_Score, fill = Malignant_Subcluster)) +
  geom_violin(trim = FALSE, alpha = 0.8, scale = "width") +
  geom_boxplot(width = 0.15, fill = "white", outlier.shape = NA) +
  theme_classic(base_size = 15) +
  labs(title = "Stemness across Malignant Subclusters",
       x = "Malignant Subclusters (EPCs)", 
       y = "CytoTRACE Score") +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"),
        axis.text.x = element_text(angle = 45, hjust = 1, face = "bold"),
        legend.position = "none") +
  # 添加组间整体显著性比较 (Kruskal-Wallis test)
  stat_compare_means(method = "kruskal.test", label.y = max(plot_data$CytoTRACE_Score) + 0.05)

ggsave(paste0(dir_out, "Fig3E_CytoTRACE_by_EPC.pdf"), plot = p_3e, width = 8, height = 6)

cat(">>> SUCCESS! Figure 3E completed. The Boss among EPCs is revealed!\n")
