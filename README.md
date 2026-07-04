# meCAF_CRC_metabolism

**Metabolic intermediate state of cancer-associated fibroblasts in colorectal cancer: a single-cell and spatial transcriptomics analysis**

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.XXXXX.svg)](https://doi.org/10.5281/zenodo.XXXXX)

## Overview

This repository contains the complete analysis scripts for the study identifying **meCAF** — a metabolically active, HIF1A-driven intermediate state of cancer-associated fibroblasts (CAFs) in colorectal cancer (CRC). 

The study integrates:
- **Single-cell RNA-seq** (GSE132465, GSE144735; 86,142 cells)
- **Spatial transcriptomics** (GSE267401; 4 CRC sections)
- **Internal Visium validation** (1 CRC section)
- **Bulk transcriptomics** (TCGA-COADREAD, n=390)

## Pipeline Structure

```
2_Scripts/
├── 01_CRC_TME_Atlas_SCT_Pipeline-v2.R      # QC, integration, clustering (Seurat SCT)
├── 02_Advanced_Plots_Module8.R              # UMAP visualizations
├── 02c_Data_Inspect_and_RoE.R              # Data quality inspection
├── 02d_Fix_BarPlot.R                       # Bar plot corrections
├── 02_Figure_1D.R                          # CAF marker DotPlot (Fig1D)
├── 03_CAF_Subclustering_Phase1.R           # CAF sub-clustering
├── 04_CAF_Trajectory_Phase2_CNS.R          # Pseudotime trajectory (Slingshot)
├── 04c_Plot_Trajectory.R                   # Trajectory plotting
├── 04d_Plot_Final_Figures_Perfect.R        # Final figure assembly
├── 04e_Plot_All_Figures_V3_Ultimate-1.R    # Comprehensive figure generation
├── 04j_Plot_CAF_Stage_Merged_Final_Optimized.R
├── 04m_Clean_TCGA_Legacy.R                 # TCGA data cleaning
├── 04n_Plot_KM_Survival.R                  # Kaplan-Meier survival analysis
├── 04p_Plot_Monocle_Trajectory.R           # Monocle pseudotime (cross-validation)
├── 05a_Plot_Tissue_Distribution.R          # Tissue distribution analysis
├── 05c_Prepare_Gene_Pos.R                  # Gene position preparation
├── 05c_Run_InferCNV_Pipeline.R             # InferCNV copy number analysis
├── 05d_Fix_CytoTRACE_Violin.R              # CytoTRACE violin repair
├── 05e_Recluster_Malignant.R               # Malignant cell reclustering
├── 05f_Fig3E_CytoTRACE_by_EPC.R            # CytoTRACE by epithelial content
├── 05g_Seek_and_Plot_Stage.R               # Stage discovery & plotting
├── 05j_Stat_Validate_EPC3_Stage_Fixed.R    # Statistical validation (fixed)
├── 05j_Stat_Validate_EPC3_Stage.R          # Statistical validation
├── 06a_EPC3_Target_Discovery_Fixed.R       # Target discovery
├── 07a_Hallmark_Pathway_Dotplot_Fixed.R    # Hallmark pathway analysis
├── fix_and_plot_cellchat.R                 # CellChat ligand-receptor analysis
├── plot_cellchat.R                         # CellChat plotting
├── plot_exhaustion.R                       # T cell exhaustion scoring
├── plot_metabolism.R                       # Metabolic pathway scoring
├── run_atlas.R                             # Full atlas pipeline runner
├── run_mini_cellchat.R                     # Mini CellChat (targeted)
└── run_tcell.R                             # T cell analysis
```

## Key Findings

| # | Finding | Evidence |
|:-:|:--------|:---------|
| 1 | **meCAF: a metabolically active CAF subset** (glycolysis 3.5×, lactate metabolism 3.67× vs iCAF) | Multi-resolution clustering, metabolic pathway scoring |
| 2 | **HIF1A-driven metabolic reprogramming** (ΔAUC +0.111) | SCENIC regulon analysis |
| 3 | **Differentiation continuum: iCAF → meCAF → myCAF** | Slingshot pseudotime, CytoTRACE (ρ = −0.417) |
| 4 | **Spatial co-localization of meCAF with lactate and T cells** | cell2location deconvolution, GSE267401 external validation (ρ = 0.38–0.66) |
| 5 | **MIF-CD74 as the core meCAF–T cell signaling axis** | CellChat + NicheNet cross-validation |

## Requirements

### R (≥ 4.2)
Core packages:
```
Seurat (≥ 5.0)
SeuratData
Signac
tidyverse (dplyr, ggplot2, tidyr)
patchwork
```

Analysis-specific packages:
```
slingshot           # Pseudotime trajectory
SCENIC (AUCell)     # Regulon activity
CytoTRACE           # Differentiation potential
CellChat            # Ligand-receptor analysis
NicheNet            # Ligand-target inference
hdWGCNA             # Co-expression network analysis
inferCNV            # Copy number inference
ComplexHeatmap      # Heatmap visualization (Fig3F)
ggdist              # Raincloud plots (Fig1E, Fig3B, Fig3D)
scattermore         # High-performance UMAP rasterization
viridis             # Color scales
```

### Python (≥ 3.8)
```
scanpy
cell2location       # Spatial deconvolution (GPU recommended)
matplotlib
seaborn
scipy
```

### External tools
- **CMScaller** (R/Bioconductor) — CMS classification
- **METAflux** — Metabolic pathway activity estimation

## Data Availability

All sequencing data are publicly available:

| Data | Accession | Source |
|:-----|:----------|:-------|
| scRNA-seq (discovery) | GSE132465 | GEO / NCBI |
| scRNA-seq (validation) | GSE144735 | GEO / NCBI |
| Spatial transcriptomics | GSE267401 | GEO / NCBI |
| Bulk RNA-seq + clinical | TCGA-COADREAD | GDC Data Portal |
| Immunotherapy cohort | IMvigor210 | http://research-pub.gene.com/IMvigor210CoreBiologies/ |

Processed data objects (Seurat RDS, AnnData h5ad) are available on Zenodo: [10.5281/zenodo.XXXXX](https://doi.org/10.5281/zenodo.XXXXX)

## Reproducibility

1. Clone this repository
2. Download raw data from GEO/TCGA (see Data Availability above)
3. Place data files in a `data/` directory (symlink to `3_Data/`)
4. Run scripts in numerical order:
   ```bash
   # Step 1: Create the TME atlas
   Rscript 01_CRC_TME_Atlas_SCT_Pipeline-v2.R
   
   # Step 2: CAF sub-clustering
   Rscript 03_CAF_Subclustering_Phase1.R
   
   # Step 3: Trajectory analysis
   Rscript 04_CAF_Trajectory_Phase2_CNS.R
   
   # ... follow numerical order for subsequent analyses
   ```

**Compute environment:**
- OS: CentOS 7
- RAM: 128 GB
- GPU: NVIDIA A100 (40 GB) — required for cell2location
- CPU: 32 cores

## Citation

If you use this code or data in your research, please cite:

> [Authors]. Metabolic intermediate state of cancer-associated fibroblasts in colorectal cancer. *eBioMedicine*. 2026.

## License

This repository is provided for reproducibility and educational purposes. Contact the corresponding author for commercial use.

## Contact

Zhou Man — [your institution] — [your email]
