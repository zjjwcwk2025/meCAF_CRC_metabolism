# ===================================================================
# CRC Project: Target Extraction & Exhaustion Plotting (English Version)
# ===================================================================
library(Seurat)
library(ggplot2)

# 0. TME Mapping
message(">>> Loading CAF data to define TME status...")
caf_obj <- readRDS("Checkpoint2_CAF_Only.rds")

caf_table <- table(caf_obj$orig.ident, caf_obj$LDHA_Gradient)
high_caf_count <- caf_table[, "myCAF_LDHA_High"]
low_caf_count <- caf_table[, "iCAF_LDHA_Low"]

high_samples <- names(high_caf_count[high_caf_count > low_caf_count])
low_samples <- names(low_caf_count[low_caf_count >= high_caf_count])

rm(caf_obj); gc()

# 1. Load Subclustered T cells
message(">>> Loading Subclustered T cell data...")
t_obj <- readRDS("CRC_T_cells_Subclustered.rds")

t_obj$Sample_TME <- "Mixed"
t_obj$Sample_TME[t_obj$orig.ident %in% high_samples] <- "LDHA_High_TME"
t_obj$Sample_TME[t_obj$orig.ident %in% low_samples] <- "LDHA_Low_TME"

t_obj <- subset(t_obj, subset = Sample_TME != "Mixed")

# Group 1: Treg
message(">>> Processing Cluster 1 (Treg)...")
treg_obj <- subset(t_obj, idents = 1)
DefaultAssay(treg_obj) <- "RNA"
treg_obj <- JoinLayers(treg_obj)
treg_obj <- NormalizeData(treg_obj)

treg_markers <- c("FOXP3", "ENTPD1", "NT5E", "CTLA4", "TIGIT")
valid_treg_markers <- intersect(treg_markers, rownames(treg_obj))

p_treg <- VlnPlot(treg_obj, features = valid_treg_markers, group.by = "Sample_TME", 
                  cols = c("#E64B35", "#3C5488"), pt.size = 0, assay = "RNA") & theme_classic()
ggsave("Figure4_Real_Treg_Exhaustion.pdf", p_treg, width = 10, height = 6)

# Group 2: CD8+ T
message(">>> Processing Cluster 8 (Exhausted CD8+ T)...")
tex_obj <- subset(t_obj, idents = 8)
DefaultAssay(tex_obj) <- "RNA"
tex_obj <- JoinLayers(tex_obj)
tex_obj <- NormalizeData(tex_obj)

tex_markers <- c("HAVCR2", "PDCD1", "CTLA4", "TIGIT", "GZMB", "IFNG")
valid_tex_markers <- intersect(tex_markers, rownames(tex_obj))

p_tex <- VlnPlot(tex_obj, features = valid_tex_markers, group.by = "Sample_TME", 
                 cols = c("#E64B35", "#3C5488"), pt.size = 0, assay = "RNA") & theme_classic()
ggsave("Figure5_Real_CD8_Exhaustion.pdf", p_tex, width = 10, height = 6)

message(">>> SUCCESS: All targets extracted and plots saved successfully!")