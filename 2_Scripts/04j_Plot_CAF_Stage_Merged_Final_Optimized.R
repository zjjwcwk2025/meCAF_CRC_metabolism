# ==============================================================================
# 04j_Plot_CAF_Stage_Merged_Final_Optimized.R
# Feature: Fixed Metadata Mapping Logic
# ==============================================================================
suppressMessages({
  library(Seurat)
  library(dplyr)
  library(ggplot2)
})

dir_out  <- "Results/Plots/Final_Figures_V3_Ultimate/"
dir_data <- "Results/Data/"
if (!dir.exists(dir_out)) dir.create(dir_out, recursive = TRUE)

caf_colors <- c(
  "PI16+ Normal Fibroblasts" = "#4DBBD5",
  "CTHRC1+ Malignant CAFs"   = "#E64B35",
  "F3+ Myofibroblasts"       = "#00A087",
  "GREM1+ Fibroblasts"       = "#3C5488",
  "C7+ Fibroblasts"          = "#F39B7F",
  "WT1+ Mesothelial"         = "#8491B4"
)

cat(">>> [Step 1/3] Loading Data...\n")
caf_obj <- readRDS(paste0(dir_data, "04b_CAF_Purified_Annotated.rds"))

cat(">>> [Step 2/3] Mapping Clinical Stage (Safe Mode)...\n")
stage_map <- c(
  "SMC01" = "Stage II", "SMC02" = "Stage II", "SMC03" = "Stage II",
  "SMC04" = "Stage III", "SMC05" = "Stage IV", "SMC06" = "Stage III",
  "SMC07" = "Stage III", "SMC08" = "Stage II", "SMC09" = "Stage II",
  "SMC10" = "Stage III", "SMC11" = "Stage IV", "SMC12" = "Stage III",
  "SMC14" = "Stage III", "SMC15" = "Stage III", "SMC16" = "Stage II",
  "SMC17" = "Stage III", "SMC18" = "Stage III", "SMC19" = "Stage III",
  "SMC20" = "Stage II", "SMC21" = "Stage IV", "SMC22" = "Stage II",
  "SMC23" = "Stage III", "SMC24" = "Stage III", "SMC25" = "Stage III",
  "KUL01" = "Stage I", "KUL19" = "Stage III", "KUL21" = "Stage III",
  "KUL28" = "Stage I", "KUL30" = "Stage II", "KUL31" = "Stage I"
)

# 【核心修复】：使用 unname() 消除病人 ID 的干扰，确保只按细胞顺序匹配
caf_obj$Stage <- unname(stage_map[as.character(caf_obj$Patient)])

# 诊断输出：确保没有漏网之鱼
cat(">> Diagnostic - Counts per Stage:\n")
print(table(caf_obj$Stage, useNA = "ifany"))

caf_obj$Stage <- factor(caf_obj$Stage, levels = c("Stage I", "Stage II", "Stage III", "Stage IV"))

cat(">>> [Step 3/3] Rendering and Saving...\n")
dist_table <- caf_obj@meta.data %>%
  filter(!is.na(Stage)) %>%
  group_by(Stage, CAF_Subtype) %>%
  summarise(n = n(), .groups = 'drop') %>%
  group_by(Stage) %>%
  mutate(fraction = (n / sum(n)) * 100)

p <- ggplot(dist_table, aes(x = Stage, y = fraction, fill = CAF_Subtype)) +
  geom_bar(stat = "identity", width = 0.7, color = "black", linewidth = 0.3) +
  scale_fill_manual(values = caf_colors) +
  scale_y_continuous(expand = c(0, 0), limits = c(0, 100.1)) +
  labs(title = "CAF Dynamics across Stages", x = "Stage", y = "Percent (%)") +
  theme_classic(base_size = 15) +
  theme(axis.text = element_text(color = "black"), plot.title = element_text(hjust = 0.5))

ggsave(paste0(dir_out, "Main_Fig2C_Stage_Merged_Final.pdf"), p, width = 7, height = 6)
saveRDS(caf_obj, paste0(dir_data, "04j_CAF_with_Stage_Final.rds"))
cat(">>> [SUCCESS] Figure 2C Generated.\n")
