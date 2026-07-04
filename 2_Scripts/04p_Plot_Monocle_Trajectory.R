# ==============================================================================
# 04p_Plot_Monocle_Trajectory.R
# Feature: Direct ggplot2 Reconstruction with Consistent Subtype Colors
# ==============================================================================
cat(">>> [Step 1/4] Loading stable core dependencies...\n")
suppressMessages({
  library(monocle)
  library(Seurat)
  library(dplyr)
  library(ggplot2)
  library(igraph)
})

dir_out <- "Results/Plots/Final_Figures_V3_Ultimate/"
dir_data <- "Results/Data/"
monocle_path <- paste0(dir_data, "06_CAF_Monocle_Finished.rds")

# ------------------------------------------------------------------------------
# CORE FIX: Define Custom Colors to Match Other Figures
# 请根据您 Seurat 对象中 DimPlot 的实际颜色修改以下 Hex 色值
# ------------------------------------------------------------------------------
caf_colors <- c(
  "C7+ Fibroblasts"         = "#1B9E77",
  "CTHRC1+ Malignant CAFs"  = "#D95F02",
  "F3+ Myofibroblasts"      = "#7570B3",
  "GREM1+ Fibroblasts"      = "#E7298A",
  "PI16+ Normal Fibroblasts" = "#66A61E",
  "WT1+ Mesothelial"        = "#E6AB02"
)

cat(">>> [Step 2/4] Extracting raw coordinates and Tree structure...\n")
cds <- readRDS(monocle_path)

# 1. 提取细胞坐标和元数据
ica_space <- t(reducedDimS(cds)) %>% as.data.frame()
colnames(ica_space) <- c("Component_1", "Component_2")
ica_space$Cell_ID <- rownames(ica_space)

pdata <- pData(cds) %>% as.data.frame()
pdata$Cell_ID <- rownames(pdata)
plot_df <- left_join(ica_space, pdata, by = "Cell_ID")

# 2. 提取进化树主干 (Principal Graph)
dp_mst <- minSpanningTree(cds)
edge_list <- as_edgelist(dp_mst)
reduced_dim_Y <- t(reducedDimK(cds)) %>% as.data.frame()
colnames(reduced_dim_Y) <- c("Y_1", "Y_2")
reduced_dim_Y$Node_ID <- rownames(reduced_dim_Y)

edge_df <- data.frame(
  x = reduced_dim_Y$Y_1[match(edge_list[,1], reduced_dim_Y$Node_ID)],
  y = reduced_dim_Y$Y_2[match(edge_list[,1], reduced_dim_Y$Node_ID)],
  xend = reduced_dim_Y$Y_1[match(edge_list[,2], reduced_dim_Y$Node_ID)],
  yend = reduced_dim_Y$Y_2[match(edge_list[,2], reduced_dim_Y$Node_ID)]
)

# 3. 拟时序自动纠偏 (State 7 Fix)
target_col <- "CAF_Subtype"
state_7_cells <- rownames(pdata[pdata$State == "7", ])
root_node <- rownames(reduced_dim_Y)[1]
if(length(state_7_cells) > 0) {
    closest_node_idx <- cds@auxOrderingData$DDRTree$pr_graph_cell_proj_closest_vertex[state_7_cells[1], 1]
    root_node <- rownames(reduced_dim_Y)[closest_node_idx]
}

node_dists <- igraph::distances(dp_mst, v = root_node, to = V(dp_mst), mode = "all")
cell_projection <- cds@auxOrderingData$DDRTree$pr_graph_cell_proj_closest_vertex
plot_df$Pseudotime_Corrected <- as.numeric(node_dists[cell_projection[plot_df$Cell_ID, 1]])

cat(">>> [Step 3/4] Rendering Figures with Consistent Colors...\n")

# Plot A: Subtype Map (使用 scale_color_manual 强制对齐颜色)
p1 <- ggplot(plot_df, aes(x = Component_1, y = Component_2)) +
  geom_point(aes(color = .data[[target_col]]), size = 0.8, alpha = 0.7) +
  geom_segment(data = edge_df, aes(x=x, y=y, xend=xend, yend=yend), color = "black", linewidth = 0.6) +
  scale_color_manual(values = caf_colors) + # 核心修复点
  theme_classic(base_size = 15) +
  labs(title = "CAF Trajectory (Subtype)", color = "Subtype") +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"),
        legend.position = "right")

# Plot B: Pseudotime Clock
p2 <- ggplot(plot_df, aes(x = Component_1, y = Component_2)) +
  geom_point(aes(color = Pseudotime_Corrected), size = 0.8, alpha = 0.7) +
  geom_segment(data = edge_df, aes(x=x, y=y, xend=xend, yend=yend), color = "black", linewidth = 0.6) +
  scale_color_viridis_c(option = "C") +
  theme_classic(base_size = 15) +
  labs(title = "CAF Trajectory (Pseudotime)", color = "Pseudotime") +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"),
        legend.position = "right")

# Save results
ggsave(paste0(dir_out, "Main_Fig2H_Trajectory_Subtype_Corrected.pdf"), p1, width = 7, height = 5)
ggsave(paste0(dir_out, "Main_Fig2H_Trajectory_Time_Corrected.pdf"), p2, width = 7, height = 5)

cat(">>> SUCCESS! Colors are now consistent across all figures.\n")
