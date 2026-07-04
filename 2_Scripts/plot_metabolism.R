# ===================================================================
# CRC Project: Metabolic Coupling (CAF -> Tumor) 
# ===================================================================
library(Seurat)
library(ggplot2)
library(patchwork)

message(">>> Loading the full CRC Atlas...")
scRNA <- readRDS("CRC_Final_Atlas.rds")

# Ensure RNA assay and valid data layer
DefaultAssay(scRNA) <- "RNA"
scRNA <- JoinLayers(scRNA)
scRNA <- NormalizeData(scRNA)

# ==========================================
# Part 1: CAF Lactate Export (LDHA & MCT4)
# ==========================================
message(">>> Plotting CAF Metabolic profiles...")
caf_clusters <- c("myCAF_LDHA_High", "myCAF_LDHA_Mid", "iCAF_LDHA_Low", "LDHA_Neg")
caf_obj <- subset(scRNA, subset = Fine_Annotation %in% caf_clusters)

# Reorder factor for logical plotting progression
caf_obj$Fine_Annotation <- factor(caf_obj$Fine_Annotation, levels = c("LDHA_Neg", "iCAF_LDHA_Low", "myCAF_LDHA_Mid", "myCAF_LDHA_High"))

p_caf <- VlnPlot(caf_obj, features = c("LDHA", "SLC16A3"), group.by = "Fine_Annotation", pt.size = 0) & theme_classic()
ggsave("Figure6_CAF_MCT4_Export.pdf", p_caf, width = 10, height = 5)

rm(caf_obj); gc()

# ==========================================
# Part 2: Tumor Lactate Import & PD-L1
# ==========================================
message(">>> Defining TME and Plotting Tumor profiles...")

# Recreate TME labels using CAF ratios
caf_table <- table(scRNA$orig.ident, scRNA$Fine_Annotation)
high_samples <- names(which(caf_table[, "myCAF_LDHA_High"] > caf_table[, "iCAF_LDHA_Low"]))
low_samples <- names(which(caf_table[, "iCAF_LDHA_Low"] >= caf_table[, "myCAF_LDHA_High"]))

# Extract Tumor cells (Epithelial cells in our annotation)
tumor_obj <- subset(scRNA, subset = Fine_Annotation == "Epithelial cells")

# Assign TME status
tumor_obj$Sample_TME <- "Mixed"
tumor_obj$Sample_TME[tumor_obj$orig.ident %in% high_samples] <- "LDHA_High_TME"
tumor_obj$Sample_TME[tumor_obj$orig.ident %in% low_samples] <- "LDHA_Low_TME"

# Filter out mixed and plot
tumor_obj <- subset(tumor_obj, subset = Sample_TME != "Mixed")
tumor_obj$Sample_TME <- factor(tumor_obj$Sample_TME, levels = c("LDHA_Low_TME", "LDHA_High_TME"))

p_tumor <- VlnPlot(tumor_obj, features = c("SLC16A1", "CD274"), group.by = "Sample_TME", cols = c("#3C5488", "#E64B35"), pt.size = 0) & theme_classic()
ggsave("Figure7_Tumor_MCT1_PDL1.pdf", p_tumor, width = 10, height = 5)

message(">>> SUCCESS: Metabolic coupling plots generated successfully!")