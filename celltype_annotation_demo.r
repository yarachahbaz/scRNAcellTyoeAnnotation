# scRNA-seq Cell Type Annotation Demo
# Dataset: PBMC 3k (Peripheral Blood Mononuclear Cells)
# Package: Seurat

library(Seurat)
library(SeuratData)
library(ggplot2)

# 1. LOAD DATA
InstallData("pbmc3k")
data("pbmc3k")

pbmc <- pbmc3k
cat("Dataset loaded:", ncol(pbmc), "cells,", nrow(pbmc), "genes\n")


# 2. QUALITY CONTROL
# mitochondrial gene % is a proxy for cell viability -- high MT% = dying cell
pbmc[["percent.mt"]] <- PercentageFeatureSet(pbmc, pattern = "^MT-")

pbmc <- subset(pbmc,
               subset = nFeature_RNA > 200 &
                        nFeature_RNA < 2500 &
                        percent.mt < 5)

cat("After QC:", ncol(pbmc), "cells remain\n")


# 3. NORMALISATION
# divides by total counts per cell, scales to 10,000, then log-transforms
# (not 1000 -- checked the Seurat docs, default scale factor is 10000)
pbmc <- NormalizeData(pbmc,
                      normalization.method = "LogNormalize",
                      scale.factor = 10000)


# 4. FEATURE SELECTION
pbmc <- FindVariableFeatures(pbmc,
                             selection.method = "vst",
                             nfeatures = 2000)

top10 <- head(VariableFeatures(pbmc), 10)
print(top10)


# 5. SCALING
pbmc <- ScaleData(pbmc)


# 6. PCA
pbmc <- RunPCA(pbmc, features = VariableFeatures(pbmc), npcs = 50)

cat("\nTop genes driving PC1:\n")
print(pbmc[["pca"]]@feature.loadings[, 1] |> sort(decreasing = TRUE) |> head(5))


# 7. CLUSTERING
# tried resolution 0.8 first but gave too many clusters for this dataset, 0.5 is cleaner
pbmc <- FindNeighbors(pbmc, dims = 1:10)
pbmc <- FindClusters(pbmc, resolution = 0.5)

cat("\nCell counts per cluster:\n")
print(table(pbmc$seurat_clusters))


# 8. UMAP
pbmc <- RunUMAP(pbmc, dims = 1:10)

umap_plot <- DimPlot(pbmc,
                     reduction = "umap",
                     label = TRUE,
                     pt.size = 0.5) +
             ggtitle("PBMC 3k -- Seurat Clusters") +
             theme_minimal()

ggsave("umap_clusters.png", plot = umap_plot, width = 7, height = 5, dpi = 150)


# 9. CELL TYPE SCORING
# using known marker gene sets and AddModuleScore to assign identities

marker_genes <- list(
  T_cells      = c("CD3D", "CD3E", "CD8A", "CD4"),
  B_cells      = c("MS4A1", "CD79A", "CD79B"),
  NK_cells     = c("GNLY", "NKG7", "GZMB"),
  Monocytes    = c("CD14", "LYZ", "CST3"),
  Dendritic    = c("FCER1A", "CST3", "IL3RA"),
  Platelets    = c("PPBP", "PF4")
)

pbmc <- AddModuleScore(pbmc,
                       features = marker_genes,
                       name     = "CellType_Score")

score_cols <- paste0("CellType_Score", seq_along(marker_genes))
names(score_cols) <- names(marker_genes)

cat("\nMean module scores per cell type:\n")
for (ct in names(marker_genes)) {
  mean_score <- mean(pbmc@meta.data[[score_cols[ct]]])
  cat(sprintf("  %-15s %.4f\n", ct, mean_score))
}


# 10. ASSIGN CELL TYPE TO EACH CELL
score_matrix <- pbmc@meta.data[, score_cols]
colnames(score_matrix) <- names(marker_genes)

pbmc$predicted_celltype <- apply(score_matrix, 1, function(row) {
  names(which.max(row))
})

cat("\nPredicted cell type distribution:\n")
print(table(pbmc$predicted_celltype))


# 11. PLOT BY PREDICTED CELL TYPE
celltype_plot <- DimPlot(pbmc,
                         reduction = "umap",
                         group.by  = "predicted_celltype",
                         label     = TRUE,
                         pt.size   = 0.5) +
                 ggtitle("PBMC 3k -- Predicted Cell Types") +
                 theme_minimal()

ggsave("umap_celltypes.png", plot = celltype_plot, width = 8, height = 5, dpi = 150)

cat("\nDone.\n")
