# ===================================================================
# CRC Project: CellChat Fix & Master Plot
# ===================================================================
library(CellChat)
library(ggplot2)

message(">>> Loading the unfinished CellChat object...")
cellchat <- readRDS("Checkpoint3_CellChat_Final.rds")

# 1. Run the missing aggregation steps
message(">>> Computing pathway probabilities and aggregating network...")
cellchat <- computeCommunProbPathway(cellchat)
cellchat <- aggregateNet(cellchat)

# Save the truly finished object so we never have to do this again
saveRDS(cellchat, "Checkpoint3_CellChat_Complete.rds")

# 2. Print what pathways we actually have
pathways <- cellchat@netP$pathways
message(">>> Now the available pathways are: ", paste(pathways, collapse=", "))

# 3. Generate a Master Bubble Plot for ALL pathways
message(">>> Generating Master Bubble Plot (CAFs -> Immune)...")
caf_sources <- c("myCAF_LDHA_High", "iCAF_LDHA_Low")
immune_targets <- c("T cells", "Myeloids")

# By not specifying 'signaling', it plots all significant pathways
p_bubble <- netVisual_bubble(cellchat, 
                             sources.use = caf_sources, 
                             targets.use = immune_targets, 
                             remove.isolate = FALSE,
                             title.name = "All Significant Signals: CAFs to Immune")

# We make the height larger (12) because there might be many pathways
ggsave("Figure8_CellChat_Bubble_All.pdf", p_bubble, width = 10, height = 12)

message(">>> SUCCESS: Object fixed and Figure8_CellChat_Bubble_All.pdf saved!")