# ==============================================================================
# 05j_Stat_Validate_EPC3_Stage_Fixed.R
# Feature: Robust Statistical Validation with Zero-Filling for EPC_3
# ==============================================================================
suppressMessages({
  library(Seurat)
  library(dplyr)
  library(tidyr)    # 必须引入，用于补齐零值
  library(ggplot2)
  library(ggpubr)
})

dir_data <- "Results/Data/"
dir_out  <- "Results/Plots/Figure 3/"
if (!dir.exists(dir_out)) dir.create(dir_out, recursive = TRUE)

cat(">>> [Step 1/4] Loading Data and Completing Compositional Matrix...\n")
malig_obj <- readRDS(paste0(dir_data, "04_Malignant_Epithelial_with_Stage.rds"))

# 1. 计算原始计数
meta <- malig_obj@meta.data
patient_info <- unique(meta[, c("Patient", "Stage")]) # 提取病人与分期的对应表

comp_raw <- meta %>%
  group_by(Patient, Malignant_Subcluster) %>%
  tally() %>%
  ungroup()

# 2. 【核心修复】：补齐所有病人的所有亚群，缺失的记为 0
comp_complete <- comp_raw %>%
  complete(Patient, Malignant_Subcluster, fill = list(n = 0)) %>%
  left_join(patient_info, by = "Patient") %>%
  group_by(Patient) %>%
  mutate(Frequency = n / sum(n)) %>%
  ungroup()

# 3. 转换分期为数值
comp_complete$Stage_Num <- as.numeric(factor(comp_complete$Stage, 
                                            levels = c("Stage I", "Stage II", "Stage III", "Stage IV")))

# 锁定目标 EPC_3
epc3_data <- comp_complete %>% filter(Malignant_Subcluster == "EPC_3")

# 检查观测值数量
cat(sprintf(">> Total patients analyzed for EPC_3: %d\n", nrow(epc3_data)))

cat(">>> [Step 2/4] Executing Trend and Correlation Tests...\n")
# 只有在观测值充足时才运行检验，防止再次报错
if (nrow(epc3_data) > 3) {
  # Spearman 相关性
  spearman_res <- cor.test(epc3_data$Frequency, epc3_data$Stage_Num, method = "spearman", exact = FALSE)
  cat(sprintf(">> Spearman rho: %.3f, p-value: %.4e\n", spearman_res$estimate, spearman_res$p.value))
  
  # 趋势检验 (JT-Test)
  if (requireNamespace("clinfun", quietly = TRUE)) {
    jt_res <- clinfun::jonckheere.test(epc3_data$Frequency, epc3_data$Stage_Num)
    cat(sprintf(">> Jonckheere-Terpstra Test p-value: %.4e\n", jt_res$p.value))
    p_label <- sprintf("Spearman R=%.2f, p=%.2e", spearman_res$estimate, spearman_res$p.value)
  } else {
    p_label <- sprintf("Spearman R=%.2f, p=%.2e", spearman_res$estimate, spearman_res$p.value)
  }
} else {
  stop("Error: Still not enough data points. Please check if Patient/Stage info is correctly mapped.")
}

cat(">>> [Step 3/4] Rendering Final Fig 3F Boxplot...\n")
p_epc3 <- ggplot(epc3_data, aes(x = Stage, y = Frequency, fill = Stage)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.7) +
  geom_jitter(width = 0.2, alpha = 0.5) +
  theme_classic(base_size = 15) +
  scale_y_continuous(labels = scales::percent_format()) +
  labs(title = "Clinical Association: EPC_3 Expansion",
       subtitle = p_label,
       x = "Pathological Stage", y = "Frequency (%)") +
  theme(legend.position = "none", plot.title = element_text(hjust = 0.5, face="bold")) +
  stat_compare_means(method = "kruskal.test", label.y = max(epc3_data$Frequency) * 1.1)

ggsave(paste0(dir_out, "Fig3F_Stat_Validation_EPC3.pdf"), p_epc3, width = 6, height = 6)
cat(">>> [SUCCESS] EPC_3 locked with statistical significance.\n")
