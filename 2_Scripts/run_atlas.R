# ===================================================================
# CRC Project: Full Integration 
# Environment: R 4.5, 1TB RAM Optimized
# ===================================================================

# --- 1. Compute & Memory Setup ---
library(future)
plan("multisession", workers = 16) 
options(future.globals.maxSize = 600 * 1024^3) 
options(seed = TRUE)

# --- 2. Load Core Packages ---
library(Seurat)
library(data.table)
library(dplyr)
library(harmony)
library(CellChat)
library(patchwork)

clean_mem <- function() { gc(); gc() }
set.seed(42)
message(">>> System Check: 1TB Mode Active. Starting Pipeline...")

# --- 3. Set Working Directory ---
setwd("/ifs1/User/zhouman/CRC_Project")

# --- 4. Pipeline Execution Starts Here ---
message(">>> Step 1: Loading data...")

# Process GSE132465
if (file.exists("seu_132_cleaned_normalized.rds")) {
  message(">>> Loading GSE132465 from RDS...")
  seu_132 <- readRDS("seu_132_cleaned_normalized.rds")
} else {
  message(">>> Processing GSE132465 from raw counts...")
  counts_132 <- fread("GSE132465_GEO_processed_CRC_10X_raw_UMI_count_matrix.txt.gz", data.table = FALSE)
  rownames(counts_132) <- counts_132[, 1]; counts_132 <- counts_132[, -1]
  counts_132_sparse <- as(as.matrix(counts_132), "CsparseMatrix")
  meta_132 <- read.table("GSE132465_GEO_processed_CRC_10X_cell_annotation.txt.gz", header = TRUE, row.names = 1, sep = "\t")
  seu_132 <- CreateSeuratObject(counts = counts_132_sparse, meta.data = meta_132, project = "GSE132465")
  seu_132$CellType_Major <- seu_132$Cell_type
  seu_132[["percent.mt"]] <- PercentageFeatureSet(seu_132, pattern = "^MT-")
  seu_132 <- subset(seu_132, subset = nFeature_RNA > 200 & nFeature_RNA < 6000 & percent.mt < 15)
  seu_132 <- NormalizeData(seu_132)
  saveRDS(seu_132, "seu_132_cleaned_normalized.rds")
  rm(counts_132, counts_132_sparse, meta_132); gc()
}

# Process GSE144735
if (file.exists("seu_144_cleaned_normalized.rds")) {
  message(">>> Loading GSE144735 from RDS...")
  seu_144 <- readRDS("seu_144_cleaned_normalized.rds")
} else {
  message(">>> Processing GSE144735 from raw counts...")
  counts_144 <- fread("GSE144735_processed_KUL3_CRC_10X_raw_UMI_count_matrix.txt.gz", data.table = FALSE)
  rownames(counts_144) <- counts_144[, 1]; counts_144 <- counts_144[, -1]
  counts_144_sparse <- as(as.matrix(counts_144), "CsparseMatrix")
  
  meta_144 <- read.table("GSE144735_processed_KUL3_CRC_10X_annotation.txt.gz", header = TRUE, row.names = 1, sep = "\t")
  
  seu_144 <- CreateSeuratObject(counts = counts_144_sparse, meta.data = meta_144, project = "GSE144735")
  
  if("Cell_type" %in% colnames(seu_144@meta.data)){
    seu_144$CellType_Major <- seu_144$Cell_type 
  } else {
    warning("Cell_type column not found in GSE144735 metadata! Using first column as fallback.")
    seu_144$CellType_Major <- seu_144@meta.data[, 1] 
  }
  
  seu_144[["percent.mt"]] <- PercentageFeatureSet(seu_144, pattern = "^MT-")
  seu_144 <- subset(seu_144, subset = nFeature_RNA > 200 & nFeature_RNA < 6000 & percent.mt < 15)
  seu_144 <- NormalizeData(seu_144)
  
  saveRDS(seu_144, "seu_144_cleaned_normalized.rds")
  rm(counts_144, counts_144_sparse, meta_144); gc()
}

# --- 5. Integration & Harmony ---
if (file.exists("Checkpoint1_CRC_Full_Integrated.rds")) {
  message(">>> Integrated data found. Skipping SCTransform.")
  scRNA_harmony <- readRDS("Checkpoint1_CRC_Full_Integrated.rds")
} else {
  message(">>> Merging datasets (GSE132465 & GSE144735)...")
  scRNA_merged <- merge(seu_132, y = seu_144, add.cell.ids = c("G132", "G144"), project = "CRC_Atlas")
  rm(seu_132, seu_144); gc() 
  
  message(">>> Starting SCTransform (Native mode, ~3-4 hours expected)...")
  scRNA_harmony <- SCTransform(scRNA_merged, vars.to.regress = "percent.mt", verbose = TRUE) %>% 
    RunPCA(verbose = FALSE) %>% 
    RunHarmony(group.by.vars = "orig.ident", assay.use = "SCT") %>% 
    FindNeighbors(reduction = "harmony", dims = 1:30) %>% 
    RunUMAP(reduction = "harmony", dims = 1:30)
  
  saveRDS(scRNA_harmony, file = "Checkpoint1_CRC_Full_Integrated.rds")
  rm(scRNA_merged); gc()
}

# --- 6. CAF Sub-clustering & Metabolism Grading ---
message(">>> Identifying CAF subpopulations...")
caf_names <- grep("CAF|Fibro|Stroma", unique(scRNA_harmony$CellType_Major), ignore.case = TRUE, value = TRUE)
caf_obj <- subset(scRNA_harmony, subset = CellType_Major %in% caf_names)
DefaultAssay(caf_obj) <- "RNA"; caf_obj <- JoinLayers(caf_obj) 

caf_obj <- NormalizeData(caf_obj) %>% FindVariableFeatures() %>% ScaleData() %>% RunPCA(verbose = F) %>% 
  RunHarmony(group.by.vars = "orig.ident") %>% FindNeighbors(reduction = "harmony", dims = 1:15) %>% RunUMAP(reduction = "harmony", dims = 1:15) %>% FindClusters(resolution = 0.3)

# Define LDHA Gradient
ldha_expr <- GetAssayData(caf_obj, assay = "RNA", layer = "data")["LDHA", ]
expr_positive <- ldha_expr[ldha_expr > 0]
q33 <- quantile(expr_positive, 0.333); q66 <- quantile(expr_positive, 0.666)

caf_obj$LDHA_Gradient <- "LDHA_Neg"
caf_obj$LDHA_Gradient[ldha_expr >= q66] <- "myCAF_LDHA_High"
caf_obj$LDHA_Gradient[ldha_expr >= q33 & ldha_expr < q66] <- "myCAF_LDHA_Mid"
caf_obj$LDHA_Gradient[ldha_expr > 0 & ldha_expr < q33] <- "iCAF_LDHA_Low"

scRNA_harmony$Fine_Annotation <- as.character(scRNA_harmony$CellType_Major)
scRNA_harmony$Fine_Annotation[match(colnames(caf_obj), colnames(scRNA_harmony))] <- as.character(caf_obj$LDHA_Gradient)
scRNA_harmony$TME_Status <- "Mixed_TME"
scRNA_harmony$TME_Status[scRNA_harmony$Fine_Annotation == "myCAF_LDHA_High"] <- "LDHA_High_TME"
scRNA_harmony$TME_Status[scRNA_harmony$Fine_Annotation == "iCAF_LDHA_Low"] <- "LDHA_Low_TME"

saveRDS(caf_obj, "Checkpoint2_CAF_Only.rds")

# --- 7. Treg Exhaustion Analysis ---
message(">>> Analyzing Treg phenotypes...")
treg_names <- grep("Treg|Regulatory T", unique(scRNA_harmony$Fine_Annotation), value = T, ignore.case = TRUE)
if (length(treg_names) > 0) {
  treg_obj <- subset(scRNA_harmony, subset = Fine_Annotation %in% treg_names)
  treg_markers <- c("FOXP3", "ENTPD1", "NT5E", "CTLA4", "TIGIT", "HAVCR2")
  valid_markers <- intersect(treg_markers, rownames(treg_obj))
  p_fig2 <- VlnPlot(subset(treg_obj, TME_Status %in% c("LDHA_High_TME", "LDHA_Low_TME")), 
                    features = valid_markers, group.by = "TME_Status", cols = c("#E64B35", "#3C5488"), pt.size = 0) & theme_classic()
  ggsave("Figure2_Treg_Exhaustion.pdf", p_fig2, width = 10, height = 6)
}

# --- 8. CellChat Communication Mapping ---
message(">>> Starting CellChat inference...")
DefaultAssay(scRNA_harmony) <- "RNA"
scRNA_harmony <- JoinLayers(scRNA_harmony)
other_cells <- setdiff(unique(scRNA_harmony$Fine_Annotation), caf_obj$LDHA_Gradient)

run_cellchat_pro <- function(subset_names, label) {
  sub_seu <- subset(scRNA_harmony, subset = Fine_Annotation %in% subset_names)
  
  # Extract data manually for Seurat v5 compatibility
  expr_mat <- GetAssayData(sub_seu, assay = "RNA", layer = "data")
  meta_df <- sub_seu@meta.data
  
  valid_cells <- intersect(colnames(expr_mat), rownames(meta_df))
  expr_mat <- expr_mat[, valid_cells, drop = FALSE]
  meta_df <- meta_df[valid_cells, , drop = FALSE]
  
  chat <- createCellChat(object = expr_mat, meta = meta_df, group.by = "Fine_Annotation")
  chat@DB <- subsetDB(CellChatDB.human, search = "Secreted Signaling")
  
  chat <- subsetData(chat) %>% identifyOverExpressedGenes() %>% identifyOverExpressedInteractions() %>% 
    computeCommunProb(type = "triMean") %>% filterCommunication(min.cells = 10) %>% 
    computeCommunProbPathway() %>% aggregateNet()
  return(chat)
}

# Run individual group analysis
chat_low  <- run_cellchat_pro(c("iCAF_LDHA_Low", other_cells), "Low")
chat_high <- run_cellchat_pro(c("myCAF_LDHA_High", other_cells), "High")

# 【核心修复点】：添加 cell.prefix = TRUE 解决重名问题
chat_merge <- mergeCellChat(list(Low = chat_low, High = chat_high), 
                            add.names = c("Low", "High"), 
                            cell.prefix = TRUE)

# Save final results
saveRDS(chat_merge, "Checkpoint3_CellChat_Final.rds")
saveRDS(scRNA_harmony, "CRC_Final_Atlas.rds")

message(">>> SUCCESS: Full Pipeline Finished! Check your folder for RDS and PDF results.")