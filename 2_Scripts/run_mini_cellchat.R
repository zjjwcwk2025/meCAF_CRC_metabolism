# ===================================================================
# CRC Project: Targeted CellChat (CAFs -> Immune Cells) - V5 FIX
# ===================================================================
library(Seurat)
library(CellChat)
library(ggplot2)
library(patchwork)

# 1. Load Data & Subset Target Cells
message(">>> 1. Loading Atlas and Subsetting CAFs & Immune cells...")
scRNA <- readRDS("CRC_Final_Atlas.rds")

target_cells <- c("myCAF_LDHA_High", "myCAF_LDHA_Mid", "iCAF_LDHA_Low", "LDHA_Neg", "T cells", "Myeloids")
sub_obj <- subset(scRNA, subset = Fine_Annotation %in% target_cells)

DefaultAssay(sub_obj) <- "RNA"
sub_obj <- JoinLayers(sub_obj)
sub_obj <- NormalizeData(sub_obj)

rm(scRNA); gc()

# 2. Create CellChat Object (Seurat V5 Bypass Method)
message(">>> 2. Creating Targeted CellChat Object manually...")

data_input <- GetAssayData(sub_obj, assay = "RNA", layer = "data")
meta_data <- sub_obj@meta.data
cellchat <- createCellChat(object = data_input, meta = meta_data, group.by = "Fine_Annotation")


CellChatDB <- CellChatDB.human
CellChatDB.use <- subsetDB(CellChatDB, search = "Secreted Signaling") 
cellchat@DB <- CellChatDB.use

# 3. Preprocessing
message(">>> 3. Preprocessing...")
cellchat <- subsetData(cellchat)
cellchat <- identifyOverExpressedGenes(cellchat)
cellchat <- identifyOverExpressedInteractions(cellchat)

# 4. Core Inference
message(">>> 4. Inferring Communication Probabilities...")
cellchat <- computeCommunProb(cellchat)
cellchat <- filterCommunication(cellchat, min.cells = 10)
cellchat <- computeCommunProbPathway(cellchat)
cellchat <- aggregateNet(cellchat)

saveRDS(cellchat, "Mini_CellChat_CAF_Immune.rds")

# 5. Plotting Bubble Plot
message(">>> 5. Generating Bubble Plot...")
caf_sources <- c("myCAF_LDHA_High", "iCAF_LDHA_Low")
immune_targets <- c("T cells")

p_bubble <- netVisual_bubble(cellchat, 
                             sources.use = caf_sources, 
                             targets.use = immune_targets, 
                             remove.isolate = FALSE,
                             title.name = "Secreted Signals: CAFs to T cells")

ggsave("Figure8_Secreted_Signals_Bubble.pdf", p_bubble, width = 8, height = 10)

message(">>> SUCCESS: Targeted CellChat finished and plotted!")!")