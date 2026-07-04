# ==============================================================================
# 05c_Run_InferCNV_Pipeline.R
# Feature: Automated Data Preparation and InferCNV Execution
# ==============================================================================
cat(">>> [Step 1/4] Loading Seurat and InferCNV...\n")
suppressMessages({
  library(Seurat)
  if(!require(infercnv)) {
    if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
    BiocManager::install("infercnv")
    library(infercnv)
  }
})

dir_data <- "Results/Data/"
dir_out_cnv <- paste0(dir_data, "infercnv_obj/")
dir.create(dir_out_cnv, recursive = TRUE, showWarnings = FALSE)

cat(">>> [Step 2/4] Loading Atlas and Extracting Epithelial Subset...\n")
atlas <- readRDS(paste0(dir_data, "03_Final_CRC_Atlas_Annotated.rds"))
meta <- atlas@meta.data

# 自动提取上皮细胞
celltype_col <- NULL
for(col in colnames(meta)) {
  if(any(grepl("Epithelial|Epi", as.character(meta[[col]]), ignore.case=TRUE))) {
    celltype_col <- col; break
  }
}
epi_cells <- rownames(meta)[grepl("Epithelial|Epi", as.character(meta[[celltype_col]]), ignore.case = TRUE)]

# 自动提取组织来源
tissue_col <- NULL
for(col in colnames(meta)) {
  vals <- tolower(as.character(meta[[col]]))
  if(any(grepl("tumor|normal|border|paratumor", vals))) {
    tissue_col <- col; break
  }
}
if(is.null(tissue_col)) tissue_col <- "orig.ident"

# 整理分组
meta_epi <- meta[epi_cells, ]
meta_epi$CNV_Group <- ifelse(grepl("normal", meta_epi[[tissue_col]], ignore.case=TRUE), "Normal_Epi", 
                      ifelse(grepl("tumor", meta_epi[[tissue_col]], ignore.case=TRUE), "Tumor_Epi", "Border_Epi"))

# 内存保护机制 (防止服务器 OOM)
set.seed(42)
if(nrow(meta_epi) > 10000) {
  cat(">> [Optimization] Subsampling cells to prevent memory overflow...\n")
  sampled_cells <- meta_epi %>% 
    group_by(CNV_Group) %>% 
    sample_n(size = min(n(), 3000)) %>% 
    pull(rownames)
} else {
  sampled_cells <- rownames(meta_epi)
}

epi_subset <- subset(atlas, cells = sampled_cells)
meta_subset <- meta_epi[sampled_cells, ]

cat(">>> [Step 3/4] Preparing Input Matrices for InferCNV...\n")
counts_mat <- GetAssayData(epi_subset, slot = "counts")
annotations_file <- paste0(dir_out_cnv, "annotations.txt")
anno_df <- data.frame(Cell = rownames(meta_subset), Group = meta_subset$CNV_Group)
write.table(anno_df, annotations_file, sep = "\t", quote = FALSE, col.names = FALSE, row.names = FALSE)

# 使用刚才通过 biomaRt 自动生成的位置文件！
gene_pos_file <- paste0(dir_data, "infercnv_ref/hg38_gen_pos.txt")
if(!file.exists(gene_pos_file)) stop("!! ERROR: Gene position file not found. Check Step 1.")

cat(">>> [Step 4/4] Creating InferCNV Object and Running Pipeline...\n")
infercnv_obj <- CreateInfercnvObject(
  raw_counts_matrix = counts_mat,
  annotations_file = annotations_file,
  delim = "\t",
  gene_order_file = gene_pos_file,
  ref_group_names = c("Normal_Epi") 
)

cat(">> Engine ignited. This will take 1-3 hours. Please check log for progress...\n")
infercnv_obj <- infercnv::run(
  infercnv_obj,
  cutoff = 0.1, 
  out_dir = dir_out_cnv, 
  cluster_by_groups = TRUE, 
  denoise = TRUE,
  HMM = FALSE, 
  num_threads = 8, 
  write_expr_matrix = TRUE
)

cat(">>> SUCCESS! InferCNV pipeline completed.\n")
