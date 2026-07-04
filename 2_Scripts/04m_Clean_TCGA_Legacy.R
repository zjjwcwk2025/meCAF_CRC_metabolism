# ==============================================================================
# 04m_Clean_TCGA_Legacy.R
# Feature: Processing UCSC Xena Legacy Academic Datasets for Scissor
# ==============================================================================
suppressMessages({
  library(data.table)
  library(dplyr)
})

dir_data <- "Results/Data/"
cat(">>> [Step 1/3] Loading Legacy TCGA Data...\n")
expr_raw <- fread(paste0(dir_data, "raw_TCGA_COAD_expr.gz"))
clin_raw <- fread(paste0(dir_data, "raw_TCGA_COAD_clin.tsv"))

cat(">>> [Step 2/3] Parsing Clinical Survival Data (Targeted Mode)...\n")
sample_col <- colnames(clin_raw)[1]

# 基于您 grep 结果的精准列名匹配
vital_col <- grep("vital_status", colnames(clin_raw), value=TRUE, ignore.case=TRUE)[1]
death_col <- grep("days_to_death", colnames(clin_raw), value=TRUE, ignore.case=TRUE)[1]
followup_col <- grep("days_to_last_follow", colnames(clin_raw), value=TRUE, ignore.case=TRUE)[1]

# 转换生存状态 (Dead = 1, Alive = 0)
status_raw <- clin_raw[[vital_col]]
status_vec <- ifelse(grepl("dead|deceased", status_raw, ignore.case=TRUE), 1, 
              ifelse(grepl("alive|living", status_raw, ignore.case=TRUE), 0, NA))

# 提取并整合生存时间
death_time <- as.numeric(clin_raw[[death_col]])
followup_time <- as.numeric(clin_raw[[followup_col]])

# 如果死亡，采用死亡时间；如果存活，采用最后随访时间
time_vec <- ifelse(status_vec == 1, death_time, followup_time)
time_vec <- ifelse(is.na(time_vec), ifelse(!is.na(death_time), death_time, followup_time), time_vec)

surv_df <- data.frame(Patient = clin_raw[[sample_col]], time = time_vec, status = status_vec)
surv_clean <- surv_df %>% filter(!is.na(time) & !is.na(status) & time > 0)

# 截断匹配 TCGA-XX-XXXX 并去重
surv_clean$Patient <- substr(surv_clean$Patient, 1, 12) 
surv_clean <- surv_clean[!duplicated(surv_clean$Patient), ]
rownames(surv_clean) <- surv_clean$Patient
surv_clean$Patient <- NULL

cat(">>> [Step 3/3] Processing Expression Matrix...\n")
gene_col <- colnames(expr_raw)[1]

# 过滤原发肿瘤样本 (Barcode 包含 "-01")
tumor_cols <- colnames(expr_raw)[grepl("-01", colnames(expr_raw))]
expr_tumor <- expr_raw[, c(gene_col, tumor_cols), with = FALSE]

cat(">> Aggregating duplicated genes...\n")
expr_df <- as.data.frame(expr_tumor)
colnames(expr_df)[1] <- "SYMBOL"
colnames(expr_df)[-1] <- substr(colnames(expr_df)[-1], 1, 12)

# 清洗无效基因名并取均值去重
expr_final <- expr_df %>%
  filter(!is.na(SYMBOL) & SYMBOL != "" & SYMBOL != "?") %>%
  group_by(SYMBOL) %>%
  summarise(across(everything(), mean, na.rm = TRUE), .groups = 'drop') %>%
  as.data.frame()

rownames(expr_final) <- expr_final$SYMBOL
expr_final$SYMBOL <- NULL

# 取交集
common_patients <- intersect(colnames(expr_final), rownames(surv_clean))
cat(">> 成功完美匹配到", length(common_patients), "例肿瘤患者的完整数据！\n")

final_expr <- expr_final[, common_patients]
final_surv <- surv_clean[common_patients, ]

write.table(final_expr, paste0(dir_data, "TCGA_COAD_expr.txt"), sep = "\t", quote = FALSE, col.names = NA)
write.table(final_surv, paste0(dir_data, "TCGA_COAD_survival.txt"), sep = "\t", quote = FALSE, col.names = NA)

cat("\n================================================================\n")
cat(">>> 数据清洗彻底完成！TCGA 表达矩阵与生存随访数据已生成。\n")
cat(">>> 接下来，请直接运行 04l_Plot_Scissor_Real_UMAP.R 启动真实算法！\n")
cat("================================================================\n")
