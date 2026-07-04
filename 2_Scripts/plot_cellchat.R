# ===================================================================
# CRC Project: CellChat Visualization (CAF -> Immune)
# ===================================================================
library(CellChat)
library(ggplot2)
library(patchwork)

message(">>> Loading CellChat object...")
# Load the pre-computed CellChat object
cellchat <- readRDS("Checkpoint3_CellChat_Final.rds")

# Define sources (CAFs) and targets (Immune cells)
# We focus on comparing High vs Low LDHA CAFs sending signals to T cells
caf_sources <- c("myCAF_LDHA_High", "iCAF_LDHA_Low")
immune_targets <- c("T cells", "Myeloids")

# Define the critical pathways from your hypothesis
target_pathways <- c("TGFb", "CXCL", "VEGF")

# Ensure pathways exist in the data to prevent errors
valid_pathways <- intersect(target_pathways, cellchat@netP$pathways)
message(">>> Valid pathways found: ", paste(valid_pathways, collapse=", "))

# ==========================================
# Plot 1: Bubble Plot (Receptor-Ligand Pairs)
# ==========================================
if(length(valid_pathways) > 0) {
  message(">>> Generating Bubble Plot...")
  
  p_bubble <- netVisual_bubble(cellchat, 
                               sources.use = caf_sources, 
                               targets.use = immune_targets, 
                               signaling = valid_pathways, 
                               remove.isolate = FALSE,
                               title.name = "Signaling from CAFs to Immune Cells")
  
  ggsave("Figure8_CellChat_Bubble.pdf", p_bubble, width = 8, height = 7)
  message(">>> Bubble plot saved as Figure8_CellChat_Bubble.pdf")
}

# ==========================================
# Plot 2: Circle Network Plot (e.g., TGFb)
# ==========================================
if("TGFb" %in% valid_pathways) {
  message(">>> Generating TGFb Network Circle Plot...")
  
  # Note: Base R plots need pdf() and dev.off() instead of ggsave
  pdf("Figure9_TGFb_Network.pdf", width = 8, height = 8)
  netVisual_aggregate(cellchat, signaling = "TGFb", layout = "circle")
  dev.off()
  
  message(">>> Network plot saved as Figure9_TGFb_Network.pdf")
}

message(">>> SUCCESS: All CellChat visualizations completed!")