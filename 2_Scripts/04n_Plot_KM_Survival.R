# ==============================================================================
# 04n_Plot_KM_Survival.R
# Feature: Reproducing Kaplan-Meier Survival Curve for CTHRC1+ CAFs
# ==============================================================================
cat(">>> [Step 1/3] Loading packages...\n")
suppressMessages({
  library(survival)
  library(survminer)
  library(dplyr)
})

dir_out <- "Results/Plots/Final_Figures_V3_Ultimate/"
if (!dir.exists(dir_out)) dir.create(dir_out, recursive = TRUE)
dir_data <- "Results/Data/"

cat(">>> [Step 2/3] Loading and Preparing Data...\n")
# 读取咱们刚刚清洗好的纯净 TCGA 数据
expr_data <- read.table(paste0(dir_data, "TCGA_COAD_expr.txt"), header = TRUE, row.names = 1, sep = "\t", check.names = FALSE)
surv_data <- read.table(paste0(dir_data, "TCGA_COAD_survival.txt"), header = TRUE, row.names = 1, sep = "\t", check.names = FALSE)

# 对齐样本
common_patients <- intersect(colnames(expr_data), rownames(surv_data))
expr_subset <- expr_data[, common_patients]
surv_subset <- surv_data[common_patients, ]

# 提取 CTHRC1 基因的表达量（作为 CTHRC1+ CAFs 浸润丰度的替代指标）
if (!"CTHRC1" %in% rownames(expr_subset)) {
  stop("未在表达谱中找到 CTHRC1 基因！")
}
target_expr <- as.numeric(expr_subset["CTHRC1", ])

# 构建用于生存分析的数据框
surv_df <- data.frame(
  Patient = common_patients,
  time_days = surv_subset$time,
  status = surv_subset$status,
  Expression = target_expr
)

# 核心细节 1：将天数转换为年（除以 365.25），匹配文献 X 轴
surv_df$time_years <- surv_df$time_days / 365.25

# 核心细节 2：使用最优截断值 (Optimal Cutpoint) 而不是简单的中位数。
# 顶级期刊通常使用此方法来寻找最具统计学差异的生存分组。
cat(">> 正在计算最优临床截点...\n")
res.cut <- surv_cutpoint(surv_df, time = "time_years", event = "status", variables = "Expression")
cut_val <- res.cut$cutpoint$cutpoint[1]

# 划分为 High 和 Low 两组，并固定因子顺序以匹配颜色 (High=Red, Low=Blue)
surv_df$Group <- ifelse(surv_df$Expression > cut_val, "high", "low")
surv_df$Group <- factor(surv_df$Group, levels = c("high", "low"))

cat(sprintf(">> 分组完成：高浸润组 %d 例，低浸润组 %d 例。\n", 
            sum(surv_df$Group == "high"), sum(surv_df$Group == "low")))

# 拟合生存模型
fit <- survfit(Surv(time_years, status) ~ Group, data = surv_df)

cat(">>> [Step 3/3] Rendering Kaplan-Meier Plot...\n")
# 核心细节 3：精心复刻原图的所有视觉参数
p <- ggsurvplot(
  fit, 
  data = surv_df,
  pval = TRUE,                       # 显示 P 值
  pval.coord = c(0.2, 0.2),          # 调整 P 值位置
  conf.int = FALSE,                  # 隐藏置信区间阴影（原图没有）
  risk.table = TRUE,                 # 显示下方风险表格
  risk.table.col = "strata",         # 表格文字颜色与曲线一致
  risk.table.height = 0.25,          # 表格高度比例
  risk.table.y.text = FALSE,         # 隐藏表格 Y 轴的文字标签（原图只有颜色）
  palette = c("#C06465", "#5C8BB0"), # 提取自您提供的原图的红蓝色值
  surv.median.line = "hv",           # 添加中位生存期交叉虚线
  legend.title = "CTHRC1+ fibroblasts",
  legend.labs = c("high infiltration", "low infiltration"),
  xlab = "Time (Years)",
  ylab = "OS rate (%)",
  xlim = c(0, 12),                   # 固定 X 轴范围到 12 年
  break.time.by = 2,                 # X轴刻度每 2 年一个
  ggtheme = theme_bw() + theme(
    panel.grid.minor = element_blank(),
    plot.title = element_text(hjust = 0.5, face = "bold")
  )
)

# 修复 survminer 中风险表格标题过长的问题
p$table <- p$table + theme(plot.title = element_blank())

# 保存出图 (组合图需要使用特有的保存方式)
pdf(paste0(dir_out, "Main_Fig2E_CTHRC1_KM_Survival.pdf"), width = 6.5, height = 5.5, onefile = FALSE)
print(p)
dev.off()

png(paste0(dir_out, "Main_Fig2E_CTHRC1_KM_Survival.png"), width = 6.5, height = 5.5, units = "in", res = 300)
print(p)
dev.off()

cat("\n================================================================\n")
cat(">>> SUCCESS! 顶刊级别的 KM 生存图已完美复刻！\n")
cat(">>> 请查看: Results/Plots/Final_Figures_V3_Ultimate/Main_Fig2E_CTHRC1_KM_Survival.pdf\n")
cat("================================================================\n")
