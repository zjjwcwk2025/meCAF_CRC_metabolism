# ==============================================================================
# 04c_Plot_Trajectory.R
# Fast native plotting script: reads archive directly, bypasses old Monocle functions.
# ==============================================================================
Sys.setenv(LANGUAGE = "en")
options(stringsAsFactors = FALSE)

suppressMessages({
  library(Seurat)
  library(ggplot2)
  library(monocle)
  library(igraph)
})

dir_fig2 <- "Results/Plots/Figure_2/"
dir_data <- "Results/Data/"
file_monocle_rds <- paste0(dir_data, "06_CAF_Monocle_Finished.rds")

cat(">>> 1. Loading finished Monocle trajectory data (No computation needed!)...\n")
cds <- readRDS(file_monocle_rds)

# Minimalist theme (CNS Standard)
theme_cns <- theme_classic() + 
  theme(
    text = element_text(color = "black"),
    axis.text = element_text(size = 11, color = "black"),
    axis.title = element_text(size = 13, face = "bold"),
    legend.title = element_text(size = 12, face = "bold"),
    legend.text = element_text(size = 11),
    plot.title = element_text(size = 14, face = "bold", hjust = 0.5)
  )

cat(">>> 2. Extracting DDRTree geometry natively (Bypassing defunct dplyr)...\n")
# Extract cell coordinates
cell_coords <- as.data.frame(t(reducedDimS(cds)))
colnames(cell_coords) <- c("x", "y")
cell_coords$CAF_Subtype <- pData(cds)$CAF_Subtype
cell_coords$Pseudotime <- pData(cds)$Pseudotime

# Extract backbone coordinates of the evolutionary tree
pp_coords <- as.data.frame(t(reducedDimK(cds)))
colnames(pp_coords) <- c("x", "y")
pp_coords$name <- rownames(pp_coords)

# Extract connections of the evolutionary tree
mst <- minSpanningTree(cds)
edges <- igraph::as_data_frame(mst)
edges$from_x <- pp_coords[edges$from, "x"]
edges$from_y <- pp_coords[edges$from, "y"]
edges$to_x <- pp_coords[edges$to, "x"]
edges$to_y <- pp_coords[edges$to, "y"]

cat(">>> 3. Rendering High-Resolution CNS-Standard Trajectory Maps...\n")

# Plot 1: Subtype distribution trajectory
p_traj_subtype <- ggplot(cell_coords, aes(x, y)) +
  geom_point(aes(color = CAF_Subtype), size = 1.8, alpha = 0.8) +
  geom_segment(data = edges, aes(x = from_x, y = from_y, xend = to_x, yend = to_y), 
               color = "black", linewidth = 0.8) +
  theme_cns +
  scale_color_brewer(palette = "Set1") +
  labs(x = "Component 1", y = "Component 2", title = "CAF Trajectory (by Subtype)")

ggsave(paste0(dir_fig2, "Fig2H_Trajectory_Subtype.pdf"), p_traj_subtype, width = 8, height = 5, useDingbats = FALSE, dpi = 300)

# Plot 2: Pseudotime gradient plot
p_traj_time <- ggplot(cell_coords, aes(x, y)) +
  geom_point(aes(color = Pseudotime), size = 1.8, alpha = 0.8) +
  geom_segment(data = edges, aes(x = from_x, y = from_y, xend = to_x, yend = to_y), 
               color = "black", linewidth = 0.8) +
  theme_cns +
  scale_color_viridis_c(option = "plasma") +
  labs(x = "Component 1", y = "Component 2", title = "CAF Trajectory (Pseudotime)")

ggsave(paste0(dir_fig2, "Fig2H_Trajectory_Time.pdf"), p_traj_time, width = 7, height = 5, useDingbats = FALSE, dpi = 300)

cat("\n>>> BINGO! Perfect Figure 2H generated natively.\n")