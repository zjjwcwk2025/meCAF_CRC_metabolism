# ==============================================================================
# 07a_Hallmark_Pathway_Dotplot_Fixed.R
# Feature: Single-Cell Pathway Scoring and DotPlot (Perfect Y-axis Sorting)
# ==============================================================================
suppressMessages({
  library(Seurat)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
})

dir_data <- "Results/Data/"
dir_out  <- "Results/Plots/Figure 3/"
if (!dir.exists(dir_out)) dir.create(dir_out, recursive = TRUE)

cat(">>> [Step 1/5] Loading Malignant EPC Object...\n")
malig_obj <- readRDS(paste0(dir_data, "04_Malignant_Epithelial_with_Stage.rds"))
Idents(malig_obj) <- "Malignant_Subcluster"

# 缝合可能存在的 Seurat v5 图层
if ("JoinLayers" %in% ls("package:Seurat")) {
  malig_obj <- JoinLayers(malig_obj)
}

cat(">>> [Step 2/5] Fetching Hallmark Gene Sets (MSigDB)...\n")
# 自动下载 Broad Institute 的 Hallmark 通路合集
gmt_url <- "https://data.broadinstitute.org/gsea-msigdb/msigdb/release/2023.2.Hs/h.all.v2023.2.Hs.symbols.gmt"
gmt_file <- paste0(dir_data, "h.all.v2023.2.Hs.symbols.gmt")

if (!file.exists(gmt_file)) {
  tryCatch(download.file(gmt_url, gmt_file, quiet = TRUE), 
           error = function(e) cat("Download failed, using fallback...\n"))
}

hallmark_list <- list()
if (file.exists(gmt_file)) {
  lines <- readLines(gmt_file)
  for(l in lines) {
    parts <- strsplit(l, "\t")[[1]]
    pw_name <- gsub("HALLMARK_", "", parts[1]) # 去掉前缀，让图表更美观
    genes <- parts[3:length(parts)]
    hallmark_list[[pw_name]] <- genes
  }
} else {
  # 极致防断网保护：如果下载失败，提供核心代谢与恶性通路作为 Fallback
  cat("!! Warning: Network issue. Using built-in essential metabolic pathways.\n")
  hallmark_list <- list(
    FATTY_ACID_METABOLISM = c("ACAA1","ACAA2","ACADL","ACADM","ACADS","ACSL1","CPT1A","CPT2","FASN","SCD"),
    GLYCOLYSIS = c("ALDOA","ENO1","GAPDH","HK2","LDHA","PGK1","PKM","SLC2A1"),
    HYPOXIA = c("ALDOA","ENO1","HIF1A","LDHA","PGK1","SLC2A1","VEGFA"),
    EPITHELIAL_MESENCHYMAL_TRANSITION = c("CDH2","FN1","MMP2","MMP9","SNAI1","SNAI2","TWIST1","VIM"),
    ANGIOGENESIS = c("CCND2","COL4A1","FGF2","ITGAV","JAG1","JAG2","KDR","NRP1","VEGFA")
  )
}
cat(sprintf(">> Successfully loaded %d pathways.\n", length(hallmark_list)))

cat(">>> [Step 3/5] Scoring Every Single Cell for 50 Pathways (This may take 1-2 mins)...\n")
# 批量计算通路得分
malig_obj <- AddModuleScore(malig_obj, features = hallmark_list, name = "HW_")

# 修复列名：将 HW_1, HW_2 映射回真实的通路名字
pw_names <- names(hallmark_list)
for(i in 1:length(pw_names)) {
  old_col <- paste0("HW_", i)
  colnames(malig_obj@meta.data)[colnames(malig_obj@meta.data) == old_col] <- pw_names[i]
}

cat(">>> [Step 4/5] Aggregating Data for DotPlot...\n")
# 提取元数据用于绘图
meta <- malig_obj@meta.data
score_data <- meta[, c("Malignant_Subcluster", pw_names)]

# 计算每个亚群在每个通路上的：1.平均得分 2.激活细胞比例 (得分 > 0 视为激活)
plot_data <- score_data %>%
  pivot_longer(cols = all_of(pw_names), names_to = "Pathway", values_to = "Score") %>%
  group_by(Malignant_Subcluster, Pathway) %>%
  summarise(
    Mean_Score = mean(Score, na.rm = TRUE),
    Pct_Active = sum(Score > 0, na.rm = TRUE) / n(),
    .groups = "drop"
  )

# 标准化平均得分 (Z-score) 以增强颜色的对比度
plot_data <- plot_data %>%
  group_by(Pathway) %>%
  mutate(Scaled_Score = scale(Mean_Score)[,1]) %>%
  ungroup()

# =============================================================================
# 【核心修复】：强行将亚群变量转化为有序因子，打破电脑的“字母排序”
# =============================================================================
cat(">>> [Step 4.5] Fixing the sorting order of subclusters (Natural Order)...\n")
# ggplot2 的 y 轴默认是从下往上绘制。设定 20:0，可保证 0 在图表最顶端。
correct_order <- paste0("EPC_", 20:0) 
plot_data$Malignant_Subcluster <- factor(plot_data$Malignant_Subcluster, levels = correct_order)

cat(">>> [Step 5/5] Rendering High-Resolution Figure 3G...\n")
# 绘制类似文献的对角线对齐的精美气泡图
p_dot <- ggplot(plot_data, aes(x = Pathway, y = Malignant_Subcluster)) +
  geom_point(aes(size = Pct_Active, color = Scaled_Score)) +
  scale_color_gradientn(colors = c("#4575B4", "white", "#D73027"), 
                        name = "Mean expression\n(Scaled)") +
  scale_size_continuous(range = c(0, 6), labels = scales::percent, 
                        name = "Fraction of cells\nin group (%)") +
  theme_bw() +
  theme(
    axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 9, face = "bold"),
    axis.text.y = element_text(size = 10, face = "bold"),
    axis.title = element_blank(),
    panel.grid.major = element_line(color = "grey90", linewidth = 0.5),
    legend.position = "right",
    legend.title = element_text(size = 9, face = "bold")
  )

pdf_name <- paste0(dir_out, "Fig3G_Hallmark_Pathways_Dotplot.pdf")
# 动态调整图片宽度以适应 50 个通路
plot_width <- max(12, length(pw_names) * 0.25)
ggsave(pdf_name, p_dot, width = plot_width, height = 8, bg="white")

cat(sprintf(">>> [SUCCESS] Figure 3G saved at: %s\n", pdf_name))
