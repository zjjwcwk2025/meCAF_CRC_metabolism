# ==============================================================================
# 06a_EPC3_Target_Discovery_Fixed.R
# Feature: Identify Highly Specific Marker Genes for Stage IV-Dominant EPC_3
# ==============================================================================
suppressMessages({
  library(Seurat)
  library(dplyr)
})

dir_data <- "Results/Data/"
dir_out  <- "Results/Tables/"
if (!dir.exists(dir_out)) dir.create(dir_out, recursive = TRUE)

cat(">>> [1/3] Loading Malignant EPC Object...\n")
malig_obj <- readRDS(paste0(dir_data, "04_Malignant_Epithelial_with_Stage.rds"))
Idents(malig_obj) <- "Malignant_Subcluster"

# 【核心修复】：缝合 Seurat v5 的多个数据图层，为全局差异分析做准备
cat(">> Joining data layers for Seurat v5 compatibility...\n")
malig_obj <- JoinLayers(malig_obj)

cat(">>> [2/3] Executing Strict DEA for EPC_3 (Step 1 & 2 logic)...\n")
# 执行 Wilcoxon 检验，将 EPC_3 与其他所有恶性细胞对比
# 采用更严苛的条件：logfc.threshold = 0.5 (即表达量至少是其他群的 1.41 倍)
epc3_markers <- FindMarkers(malig_obj, 
                            ident.1 = "EPC_3", 
                            only.pos = TRUE, 
                            min.pct = 0.25, 
                            logfc.threshold = 0.5)

# 过滤出统计学极显著，并计算 "特异性差值" (pct.1 - pct.2)
epc3_filtered <- epc3_markers %>%
  filter(p_val_adj < 0.01) %>%
  mutate(Specificity_Delta = pct.1 - pct.2) %>%
  arrange(desc(avg_log2FC)) # 按表达差异倍数从大到小排序

cat(">>> [3/3] Saving Results and Printing Top Candidates...\n")
write.csv(epc3_filtered, paste0(dir_out, "Table_EPC3_Specific_Markers.csv"))

cat("\n====================================================================\n")
cat("🎯 TOP 15 Highly Specific Candidate Genes for EPC_3 (Your 'KLK10' pool)\n")
cat("====================================================================\n")
print(head(epc3_filtered[, c("avg_log2FC", "pct.1", "pct.2", "Specificity_Delta", "p_val_adj")], 15))
cat("====================================================================\n")
cat(">>> [SUCCESS] Candidates saved to Results/Tables/Table_EPC3_Specific_Markers.csv\n")
