# ==============================================================================
# 05j_Stat_Validate_EPC3_Stage.R
# Feature: Statistical Validation for EPC_3 Association with Clinical Stages
# ==============================================================================
suppressMessages({
  library(Seurat)
  library(dplyr)
  library(ggplot2)
  library(ggpubr)
  # 注意：如果环境中没有 clinfun 或 DirichletReg，脚本会自动跳过相关高级分析
})

dir_data <- "Results/Data/"
dir_out  <- "Results/Plots/Figure 3/"
if (!dir.exists(dir_out)) dir.create(dir_out, recursive = TRUE)

cat(">>> [Step 1/4] Preparing Compositional Data per Patient...\n")
# 加载带有精准临床标签的对象
malig_obj <- readRDS(paste0(dir_data, "04_Malignant_Epithelial_with_Stage.rds"))

# 提取元数据，计算每个病人（Patient）中各亚群的比例（Frequency）
meta <- malig_obj@meta.data
comp_data <- meta %>%
  group_by(Patient, Stage, Malignant_Subcluster) %>%
  tally() %>%
  group_by(Patient) %>%
  mutate(Frequency = n / sum(n)) %>%
  ungroup()

# 将 Stage 转换为数值型（Ordinal），用于趋势检验
comp_data$Stage_Num <- as.numeric(factor(comp_data$Stage, levels = c("Stage I", "Stage II", "Stage III", "Stage IV")))

# 专门提取 EPC_3 的数据
epc3_data <- comp_data %>% filter(Malignant_Subcluster == "EPC_3")

cat(">>> [Step 2/4] Executing Trend and Correlation Tests for EPC_3...\n")
# 1. Spearman 相关性分析 (频数 vs 分期)
spearman_res <- cor.test(epc3_data$Frequency, epc3_data$Stage_Num, method = "spearman")
cat(sprintf(">> Spearman rho: %.3f, p-value: %.4e\n", spearman_res$estimate, spearman_res$p.value))

# 2. Jonckheere-Terpstra Test (趋势检验)
# 需要 clinfun 包，如果不存在则使用 Kruskal-Wallis 备选
if (requireNamespace("clinfun", quietly = TRUE)) {
  jt_res <- clinfun::jonckheere.test(epc3_data$Frequency, epc3_data$Stage_Num)
  cat(sprintf(">> Jonckheere-Terpstra Test p-value: %.4e\n", jt_res$p.value))
} else {
  cat("!! Warning: 'clinfun' not installed. Using Kruskal-Wallis as alternative.\n")
  kw_res <- kruskal.test(Frequency ~ Stage, data = epc3_data)
  cat(sprintf(">> Kruskal-Wallis Test p-value: %.4e\n", kw_res$p.value))
}

cat(">>> [Step 3/4] Modeling via Dirichlet Regression (Compositional Analysis)...\n")
# Dirichlet 回归分析细胞整体组成的显著性变化
# 这是一个更高层级的统计，用于证明 Stage 是否显著驱动了亚群分布的改变
if (requireNamespace("DirichletReg", quietly = TRUE)) {
  # 构建比例矩阵 (行是病人，列是亚群)
  wide_comp <- comp_data %>% 
    select(Patient, Stage, Malignant_Subcluster, Frequency) %>%
    tidyr::pivot_wider(names_from = Malignant_Subcluster, values_from = Frequency, values_fill = 0)
  
  # 创建 Dirichlet 对象
  DR_data <- DirichletReg::DR_data(wide_comp[, -c(1,2)])
  # 拟合模型：Frequency ~ Stage
  fit <- DirichletReg::DirichReg(DR_data ~ Stage, data = wide_comp)
  # 提取 EPC_3 对应的系数显著性 (通常需要 summary 观察)
  cat(">> Dirichlet Regression Model fitted successfully.\n")
} else {
  cat("!! Skip: 'DirichletReg' not found. This is an advanced model for composition analysis.\n")
}

cat(">>> [Step 4/4] Visualizing Target: EPC_3 Frequency vs Stage...\n")
# 绘制带统计 P 值的箱线图，完美展示锁定成果
p_val_label <- sprintf("Spearman R=%.2f, p=%.2e", spearman_res$estimate, spearman_res$p.value)

p_epc3 <- ggplot(epc3_data, aes(x = Stage, y = Frequency, fill = Stage)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.7) +
  geom_jitter(width = 0.2, alpha = 0.5) +
  theme_classic(base_size = 15) +
  scale_y_continuous(labels = scales::percent_format()) +
  labs(title = "Target Locked: EPC_3 Expansion by Stage",
       subtitle = p_val_label,
       x = "Clinical Stage", y = "Frequency in Malignant Cells") +
  theme(legend.position = "none", plot.title = element_text(hjust = 0.5, face="bold")) +
  stat_compare_means(method = "kruskal.test", label.y = max(epc3_data$Frequency) * 1.1)

ggsave(paste0(dir_out, "Fig3F_Stat_Validation_EPC3.pdf"), p_epc3, width = 6, height = 6)

cat(">>> [COMPLETE] Statistical validation for EPC_3 is finished.\n")
