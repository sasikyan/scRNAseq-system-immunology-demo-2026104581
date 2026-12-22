# scRNAseq-system-immunology-demo-2026104581

## Project overview
This repository contains a basic single-cell RNA sequencing (scRNA-seq) analysis workflow in R using Seurat. It is designed as a reproducible demo project for medical omics and systems immunology, covering data loading, quality control, normalization, dimensionality reduction, clustering, UMAP visualization, and immune marker gene analysis.

## Research field
Medical omics and systems immunology

## Data type
Single-cell RNA-seq (10X Genomics)

## Main software and packages
- R
- Seurat
- dplyr
- ggplot2
- patchwork

## Analysis workflow
1. `scripts/01_create_seurat_object.R` - Load the 10X Genomics filtered feature barcode matrix, create a Seurat object (`min.cells = 3`, `min.features = 200`), calculate mitochondrial gene percentage (`percent.mt`), and save the raw Seurat object.
2. `scripts/02_qc_cluster_marker.R` - Visualize QC metrics, filter low-quality cells, normalize data, find highly variable genes, scale data, run PCA, build a neighbor graph, cluster cells, run UMAP, find cluster marker genes, plot immune marker genes (DotPlot and FeaturePlot), and save the processed Seurat object.

## Running order
```bash
Rscript scripts/01_create_seurat_object.R
Rscript scripts/02_qc_cluster_marker.R
```

## Input and output
- **Input**: `data/raw/filtered_feature_bc_matrix/` (10X Genomics matrix: `barcodes.tsv.gz`, `features.tsv.gz`, `matrix.mtx.gz`)
- **Intermediate object**: `results/objects/01_raw_seurat_object.rds`
- **Results tables**: `results/tables/cluster_markers.csv`
- **Figures**: `figures/figure1/QC_violin_before_filtering.pdf`, `UMAP_clusters.pdf`, `marker_dotplot.pdf`, `featureplot_marker_genes.pdf`
- **Final object**: `results/objects/02_processed_seurat_object.rds`
- **Parameter records**: `docs/analysis_notes.md`

## Directory structure
```
scRNAseq-system-immunology-demo-2026104581/
├── README.md
├── .gitignore
├── scripts/
│   ├── 01_create_seurat_object.R
│   └── 02_qc_cluster_marker.R
├── data/
│   ├── raw/
│   └── metadata/
├── results/
│   ├── objects/
│   └── tables/
├── figures/
│   └── figure1/
└── docs/
    └── analysis_notes.md
```

## Notes
- Large sequencing data and large Seurat objects are excluded by `.gitignore` and are not uploaded to GitHub. Place the 10X matrix in `data/raw/filtered_feature_bc_matrix/` locally before running the scripts.
- For human data, mitochondrial genes start with `MT-`; for mouse data, they start with `mt-`.
- Detailed QC and clustering parameters are recorded in `docs/analysis_notes.md`.
