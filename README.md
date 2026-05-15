scRNA-seq Cell Type Annotation Demo

A minimal single-cell RNA sequencing pipeline using the Seurat framework in R.
Processes a real public dataset (PBMC 3k from 10x Genomics) from raw counts to
labelled cell types, covering the core steps used in most scRNA-seq workflows.

Why this exists

Single-cell RNA sequencing lets us measure gene expression in thousands of
individual cells at once. The central challenge is figuring out what type each
cell is (a T cell, a B cell, a monocyte) from its expression profile alone.
This demo walks through that process end to end.

Dataset

**PBMC 3k** -- 2,700 peripheral blood mononuclear cells from a healthy donor,
sequenced with 10x Chromium. Freely available via the `SeuratData` package.
A standard community benchmark dataset.

Pipeline steps

- Quality control -- filters dead cells and doublets -- garbage in, garbage out
- Normalisation -- scales counts across cells -- makes cells comparable
- Feature selection -- picks 2,000 most variable genes -- reduces noise
- PCA -- compresses to 50 components -- captures main variation
- Clustering -- groups transcriptionally similar cells -- unsupervised cell grouping
- UMAP -- 2D visualisation of PCA space -- human-readable layout
- Module scoring -- scores cells against marker gene sets -- assigns biological identity

Methods

- **Normalisation:** LogNormalize (counts / total x 10,000, then log1p)
- **Variable features:** VST method, top 2,000 genes
- **Dimensionality reduction:** PCA (50 PCs) then UMAP (dims 1-10)
- **Clustering:** Shared nearest-neighbour graph, resolution 0.5
- **Cell type scoring:** `Seurat::AddModuleScore` with published PBMC markers

Marker genes used

- T cells: CD3D, CD3E, CD8A, CD4
- B cells: MS4A1, CD79A, CD79B
- NK cells: GNLY, NKG7, GZMB
- Monocytes: CD14, LYZ, CST3
- Dendritic cells: FCER1A, CST3, IL3RA
- Platelets: PPBP, PF4

Example output

```
Dataset loaded: 2700 cells, 32738 genes
After QC: 2638 cells remain

Top 10 most variable genes:
 [1] "PPBP"   "LYZ"    "S100A9" "IGKC"   "GNLY"
 [6] "FTL"    "PF4"    "FTH1"   "GNG11"  "S100A8"

Cell counts per cluster:
 0   1   2   3   4   5   6   7   8
480 374 340 318 207 166 155 125  73

Predicted cell type distribution:
  B_cells  Dendritic  Monocytes   NK_cells  Platelets    T_cells
      346         12        612        136         15       1517
```

Outputs two UMAP plots: `umap_clusters.png` (by Seurat cluster) and
`umap_celltypes.png` (by predicted cell type).

How to run

```r
# Install once
install.packages("Seurat")
install.packages("SeuratData")
install.packages("ggplot2")

# Then run the script
source("celltype_annotation_demo.R")
```

Relation to dissertation work

This pipeline mirrors the annotation approach used in my MSc dissertation on
scRNA-seq data. The key method -- scoring cells against curated marker gene sets
using `AddModuleScore` -- is a lightweight alternative to reference-based
classification tools like SingleR, and is useful when a well-curated reference
atlas is unavailable for the tissue of interest.
