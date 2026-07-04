# ==============================================================================
# 05c_Prepare_Gene_Pos.R
# Feature: Auto-generating Gene Position Matrix via Ensembl (Asia Mirror)
# ==============================================================================
cat(">>> [Step 1/2] Loading dependencies...\n")
suppressMessages({
  if(!require(biomaRt)) {
    if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
    BiocManager::install("biomaRt")
  }
  library(biomaRt)
})

dir_out <- "Results/Data/infercnv_ref/"
dir.create(dir_out, recursive = TRUE, showWarnings = FALSE)
out_file <- paste0(dir_out, "hg38_gen_pos.txt")

cat(">>> [Step 2/2] Fetching HG38 coordinates from Ensembl (Asia Mirror)...\n")
# 启用亚洲镜像，防止网络超时
ensembl <- tryCatch({
  useEnsembl(biomart = "ensembl", dataset = "hsapiens_gene_ensembl", mirror = "asia")
}, error = function(e) {
  cat(">> [Fallback] Asia mirror failed, trying primary US mirror...\n")
  useEnsembl(biomart = "ensembl", dataset = "hsapiens_gene_ensembl", mirror = "useast")
})

cat(">> Querying gene coordinates (This may take 1-2 minutes)...\n")
gene_coords <- getBM(attributes = c('hgnc_symbol', 'chromosome_name', 'start_position', 'end_position'),
                     mart = ensembl)

cat(">> Formatting standard chromosomes...\n")
# 仅保留标准染色体 (1-22, X, Y)，过滤掉无用的杂乱 contig
valid_chroms <- c(as.character(1:22), "X", "Y")
gene_coords <- gene_coords[gene_coords$chromosome_name %in% valid_chroms, ]
gene_coords <- gene_coords[gene_coords$hgnc_symbol != "", ]

# 格式化为 InferCNV 所需的四列标准格式: Gene chr start end
gene_coords$chromosome_name <- paste0("chr", gene_coords$chromosome_name)
gene_coords <- gene_coords[!duplicated(gene_coords$hgnc_symbol), ]

write.table(gene_coords, out_file, sep = "\t", quote = FALSE, col.names = FALSE, row.names = FALSE)
cat(sprintf(">>> SUCCESS! Saved %d gene coordinates to %s\n", nrow(gene_coords), out_file))
