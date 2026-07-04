# ==============================================================================
# 05d_Fix_CytoTRACE_Violin.R
# Feature: Precise Grouping & Violin Plotting using True Metadata
# ==============================================================================
suppressMessages({
  library(Seurat)
  library(ggplot2)
})

dir_data <- "Results/Data/"
dir_out <- "Results/Plots/Figure 3/"

cat(">>> [1/3] Loading Annotated CytoTRACE Object...\n")
epi_obj <- readRDS(paste0(dir_data, "03b_Epi_CytoTRACE_Annotated.rds"))

cat(">>> [2/3] Applying Precise Grouping based on 'Class' column...\n")
# 根据底层真实数据，精准一一对应映射
epi_obj$Group <- ifelse(epi_obj$Class == "Tumor", "Malignant",
                 ifelse(epi_obj$Class == "Normal", "Normal", "Border"))

cat(">> Diagnostic - Actual Cell Counts per Group:\n")
print(table(epi_obj$Group))

cat(">>> [3/3] Re-rendering CytoTRACE Violin Plot...\n")
# 仅提取 Malignant 和 Normal 组用于绘图统计
plot_data <- epi_obj@meta.data[epi_obj$Group %in% c("Malignant", "Normal"), ]
plot_data$Group <- factor(plot_data$Group, levels = c("Malignant", "Normal"))

p_vln <- ggplot(plot_data, aes(x = Group, y = CytoTRACE_Score, fill = Group)) +
  geom_violin(trim = FALSE, alpha = 0.8) +
  geom_boxplot(width = 0.1, fill = "white", outlier.shape = NA) +
  scale_fill_manual(values = c("Malignant" = "#D95F02", "Normal" = "#1B9E77")) +
  theme_classic(base_size = 15) +
  labs(title = "Stemness Potential", x = "", y = "CytoTRACE Score") +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"), legend.position = "none") +
  ggpubr::stat_compare_means(comparisons = list(c("Malignant", "Normal")), method = "wilcox.test", label = "p.format")

ggsave(paste0(dir_out, "Fig3X_CytoTRACE_Violin_Fixed.pdf"), plot = p_vln, width = 4, height = 5)

# 更新保存带有精准分组的 RDS
saveRDS(epi_obj, paste0(dir_data, "03b_Epi_CytoTRACE_Annotated.rds"))
cat(">>> SUCCESS! Perfect Violin Plot generated.\n")
