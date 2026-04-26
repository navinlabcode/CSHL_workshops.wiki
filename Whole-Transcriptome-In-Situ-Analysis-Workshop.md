# Atera In Situ Spatial Gene Expression (10x Genomics)

The **Atera In Situ** is a recently released spatial transcriptomics platform from 
10x Genomics. Atera uses an 
**in situ sequencing** approach to capture **whole-transcriptome** expression 
(>18,000 genes) directly within tissue sections at **single-cell resolution**. 


<p align="center">
  <img width="1102" alt="image" src="https://github.com/user-attachments/assets/65f20466-1ba6-435e-8d21-de9d03ecb928" />
</p>

## Technology Key Features

* **Whole Transcriptome Coverage**
  + Profiles **>18,000 genes** covering almost the entire protein-coding transcriptome
  + Available as **Atera WTA** (whole transcriptome) or **Atera Select** (targeted panels)
  + Customizable with up to **1,000 additional custom targets** via stackable panels

* **High-Throughput Tissue Analysis**
  + Imageable area of **>500 mm² per slide**, supporting up to **4 slides per run**
  + Capable of analyzing up to **1,600 mm² of tissue per week**


## Applications

* Whole-transcriptome spatially resolved profiling at **single-cell resolution**
* Large-scale discovery studies in **cancer**, **neuroscience**, and **developmental biology**
* Unbiased cell type mapping and **tumor microenvironment** characterization
* High-plex targeted spatial analysis with **Atera Select** panels

> Learn more at: [10x Genomics Atera](https://www.10xgenomics.com/platforms/atera)


# Overview


This workshop covers the analysis of **10x Genomics Xenium In Situ** whole transcriptome (WTA) data using **Seurat v5** in R. We will analyze a human breast cancer FFPE tissue section profiled with the Xenium WTA panel (~18,000 gene targets, ~170,000 cells).

**Learning objectives:**

1. Load and explore Xenium spatial transcriptomics data
2. Perform quality control and filtering
3. Normalize, cluster, and visualize cells
4. Visualize gene expression in spatial context
5. Annotate cell types using marker genes
6. Perform spatial niche analysis
7. Explore cell-cell spatial relationships

# Experiment Summary 

<p align="center">
  <img width="1566" alt="image" src="https://github.com/user-attachments/assets/1fb857e7-d62f-4b26-824f-2c731e5d2991" />
</p>

More information can be found in analysis_summary.html.

# Part 1: Setup and Data Loading

## Load Libraries

```{r libraries}
library(Seurat)       
library(ggplot2)
library(patchwork)
library(dplyr)
library(future)

packageVersion("Seurat")# v5.4.0

# Use sequential plan to avoid globals size issues with large Xenium objects
plan("sequential")
options(future.globals.maxSize = 50 * 1024^3)  # 50 GB
```

## Set Paths
```{r load_data}
# Path to raw Xenium data
# (Change this to your local Xenium data directory)
RawData_path <- "/Xenium_FullTranscript/RawData/Xenium_FT" 
# Path to processed output files
processed_path <- "/Xenium_FullTranscript/ProcessedData"
```

## Load Xenium Data

The `LoadXenium()` function reads in the Xenium output directory and creates a Seurat object with spatial coordinates and cell segmentation boundaries.

```{r load_data}
# Option 1: Load from raw Xenium output
# Path to Xenium output (Change this to your local Xenium data directory)
xenium.obj <- LoadXenium(RawData_path, fov = "fov", segmentations = NULL)
# Save
saveRDS(
  xenium.obj,
  file = file.path(processed_path, "xenium_breast_cancer_WTA_raw_170057cells.rds")
)
```

```{r load_data}
# Option 2: Load pre-computed object
xenium.obj <- readRDS(
  file.path(processed_path, "xenium_breast_cancer_WTA_raw_170057cells.rds")
)
# Quick look at the object
xenium.obj
```

> An object of class Seurat  
> 27104 features across 170057 samples within 5 assays  
> Active assay: Xenium (18028 features, 0 variable features)  
> 1 layer present: counts  
> 4 other assays present: BlankCodeword, ControlCodeword, ControlProbe, GenomicControl  
> 1 spatial field of view present: fov

```{r load_data}
head(xenium.obj,5)
```
| Cell ID     | orig.ident    | nCount_Xenium | nFeature_Xenium | segmentation_method                                      | nCount_BlankCodeword | nFeature_BlankCodeword | nCount_ControlCodeword | nFeature_ControlCodeword | nCount_ControlProbe | nFeature_ControlProbe | nCount_GenomicControl | nFeature_GenomicControl |
|------------|--------------|---------------|-----------------|-----------------------------------------------------------|----------------------|------------------------|------------------------|--------------------------|---------------------|-----------------------|-----------------------|--------------------------|
| aaaajgij-1 | SeuratProject | 5508          | 3428            | Segmented by boundary stain (ATP1A1+CD45+E-Cadherin)     | 0                    | 0                      | 1                      | 1                        | 0                   | 0                     | 4                     | 3                        |
| aaaandia-1 | SeuratProject | 6522          | 3753            | Segmented by boundary stain (ATP1A1+CD45+E-Cadherin)     | 0                    | 0                      | 0                      | 0                        | 0                   | 0                     | 5                     | 5                        |
| aaabalki-1 | SeuratProject | 1622          | 1385            | Segmented by boundary stain (ATP1A1+CD45+E-Cadherin)     | 1                    | 1                      | 0                      | 0                        | 0                   | 0                     | 5                     | 5                        |
| aaabchln-1 | SeuratProject | 812           | 745             | Segmented by boundary stain (ATP1A1+CD45+E-Cadherin)     | 0                    | 0                      | 0                      | 0                        | 0                   | 0                     | 1                     | 1                        |
| aaaccnnp-1 | SeuratProject | 2974          | 2061            | Segmented by boundary stain (ATP1A1+CD45+E-Cadherin)     | 0                    | 0                      | 0                      | 0                        | 0                   | 0                     | 3                     | 3                        |

## Check cell x/y coordinates
```{r load_data}
coords <- xenium.obj@images$fov@boundaries$centroids@coords
coords_df <- as.data.frame(coords)
coords_df$cell_id <- Cells(xenium.obj@images$fov@boundaries$centroids)

head(coords_df)
```
| cell_id    | x        | y        |
|------------|----------|----------|
| aaaajgij-1 | 74.00697 | 2732.648 |
| aaaandia-1 | 152.94557| 2721.638 |
| aaabalki-1 | 15.98353 | 2817.409 |
| aaabchln-1 | 15.05376 | 2799.583 |
| aaaccnnp-1 | 59.01640 | 2763.473 |
| aaacdfgp-1 | 62.20883 | 2758.241 |
---

# Part 2: Quality Control
## QC Metrics

Xenium data QC focuses on:

- **nCount_Xenium**: Total transcripts per cell
- **nFeature_Xenium**: Number of unique genes detected per cell

```{r qc_violin}
# Violin plots of QC metrics
pdf(file.path(processed_path, "01_qc_violin.pdf"), width = 6, height = 4)

p_qc <- VlnPlot(
  xenium.obj,
  features = c("nFeature_Xenium", "nCount_Xenium"),
  ncol = 2,
  pt.size = 0
) &
  theme(axis.text.x = element_blank())

print(p_qc)

dev.off()
```
<img width="755" height="491" alt="image" src="https://github.com/user-attachments/assets/e30bee7f-5676-4cd4-a0a4-efacae7513ba" />


## QC Summary Statistics

```{r qc_stats}
qc_stats <- data.frame(
  Metric = c("Median transcripts/cell", "Median genes/cell",
             "Mean transcripts/cell", "Mean genes/cell",
             "Min transcripts/cell", "Max transcripts/cell"),
  Value = c(
    median(xenium.obj$nCount_Xenium),
    median(xenium.obj$nFeature_Xenium),
    round(mean(xenium.obj$nCount_Xenium), 1),
    round(mean(xenium.obj$nFeature_Xenium), 1),
    min(xenium.obj$nCount_Xenium),
    max(xenium.obj$nCount_Xenium)
  )
)
knitr::kable(qc_stats, caption = "QC Summary Statistics")
```
This table summarizes the basic QC metrics for the Xenium dataset. The median number of transcripts per cell is **2,116**, with **1,543 detected genes** per cell. The mean values (**2,948 transcripts** and **1,805 genes per cell**) are higher than the medians, indicating a right-skewed distribution where a subset of cells has elevated transcript counts.

The minimum transcript count is **0**, suggesting that a small number of segmented cells have no detected transcripts. In contrast, the maximum of **26,078 transcripts** highlights substantial variability across cells, with some exhibiting much higher transcriptional activity.

| Metric                    | Value  |
|---------------------------|--------|
| Median transcripts / cell | 2,116  |
| Median genes / cell       | 1,543  |
| Mean transcripts / cell   | 2,948.3|
| Mean genes / cell         | 1,805.2|
| Min transcripts / cell    | 0      |
| Max transcripts / cell    | 26,078 |


```{r filtering}
pdf(file.path(processed_path, "02_right_skewed_distribution.pdf"), width = 7, height = 5)

median_count <- median(xenium.obj$nCount_Xenium)
mean_count <- mean(xenium.obj$nCount_Xenium)

max_y <- max(
  hist(xenium.obj$nCount_Xenium, breaks = 80, plot = FALSE)$counts
)

p_right_skew <- ggplot(xenium.obj@meta.data, aes(x = nCount_Xenium)) +
  geom_histogram(bins = 80, fill = "gray85", color = "gray35", linewidth = 0.2) +
  geom_vline(xintercept = median_count, color = "#2C7BB6", linewidth = 1.1) +
  geom_vline(xintercept = mean_count, color = "#D7191C", linewidth = 1.1) +
  annotate("label", x = median_count - 500, y = max_y * 0.95,
           label = paste0("Median = ", round(median_count)),
           color = "#2C7BB6", fill = "white") +
  annotate("label", x = mean_count + 1200, y = max_y * 0.82,
           label = paste0("Mean = ", round(mean_count, 1)),
           color = "#D7191C", fill = "white") +
  labs(
    title = "Distribution of Xenium Transcript Counts per Cell",
    subtitle = "Mean is greater than median, indicating a right-skewed distribution",
    x = "Transcripts per cell (nCount_Xenium)",
    y = "Number of cells"
  ) +
  theme_classic(base_size = 13)

print(p_right_skew)
dev.off()
```
<img width="884" height="624" alt="image" src="https://github.com/user-attachments/assets/33a77cb8-39c0-4fd0-8b69-9c372e61df1e" />

**Note:** This plot shows the distribution of transcript counts per cell. The mean is higher than the median, and the long tail extends toward higher transcript counts, indicating a **right-skewed distribution**. This suggests that most cells have moderate transcript counts, while a smaller subset has much higher transcript abundance.

```{r spatial_qc}
pdf(file.path(processed_path, "03_spatial_qc.pdf"), width = 10, height = 5)

p_spatial <- SpatialFeaturePlot(
  xenium.obj,
  features = c("nCount_Xenium", "nFeature_Xenium"),
  ncol = 2
)

print(p_spatial)
dev.off()
```
<img width="1482" alt="image" src="https://github.com/user-attachments/assets/edd3899b-1fe2-4448-b130-2bd8711799dc" />

## Downsample Top-Left Region 
### To make visualization and QC faster, we downsample cells from the top-left region of the tissue.

```{r subset_top_left}
# Define region to subset
x_min <- 4500
x_max <- 6500
y_min <- 1000
y_max <- 3000

coords_df$in_region <- coords_df$x >= x_min &
  coords_df$x <= x_max &
  coords_df$y >= y_min &
  coords_df$y <= y_max

# Plot all cells, highlighting selected region in red
pdf(file.path(processed_path, "04_cell_centroid_coordinates_region_highlight.pdf"), width = 6, height = 6)

p_coords_region <- ggplot(coords_df, aes(x = x, y = y)) +
  geom_point(color = "gray70", size = 0.1, alpha = 0.3) +
  geom_point(
    data = subset(coords_df, in_region),
    color = "red",
    size = 0.15,
    alpha = 0.7
  ) +
  coord_fixed() +
  scale_x_continuous(breaks = seq(0, max(coords_df$x), by = 1000)) +
  scale_y_continuous(breaks = seq(0, max(coords_df$y), by = 1000)) +
  labs(
    title = "Selected Spatial Region",
    subtitle = "Highlighted region: x = 4500–6500, y = 1000–3000",
    x = "X coordinate",
    y = "Y coordinate"
  ) +
  theme_classic(base_size = 13) +
  theme(
    panel.grid.major = element_line(color = "gray85", linewidth = 0.3),
    panel.grid.minor = element_blank()
  )

print(p_coords_region)
dev.off()
```
<img width="624" alt="image" src="https://github.com/user-attachments/assets/2a3a8256-1cd6-4324-8d60-be987d71970b" />

```{r subset_top_left}
# Subset cells in this region
region_cells <- coords_df$cell_id[coords_df$in_region]

xenium.region <- subset(
  xenium.obj,
  cells = region_cells
)

cat("Number of cells in selected region:", ncol(xenium.region), "\n")
```

> Number of cells in selected region: 17280

```{r save_subset_object}
# Save the top-left region Seurat object (Since this step can be time-consuming, we’ll skip it during the workshop.)
saveRDS(
  xenium.region,
  file = file.path(processed_path, "xenium_region_x4500_6500_y1000_3000.rds")
)
```

```{r plot_top_left_spatial_qc}
pdf(file.path(processed_path, "05_subset_object_spatial_qc.pdf"), width = 10, height = 5)

p_spatial_top_left <- ImageFeaturePlot(
    xenium.region,
  features = c("nCount_Xenium", "nFeature_Xenium")
)

print(p_spatial_top_left)

dev.off()
```




## Filtering

```{r filtering}
# Filter cells based on QC metrics
cat("Cells before filtering:", ncol(xenium.obj), "\n")

xenium.obj <- subset(xenium.obj,
                     subset = nCount_Xenium > 10 &
                              nFeature_Xenium > 5 &
                              nCount_Xenium < quantile(nCount_Xenium, 0.99))

cat("Cells after filtering:", ncol(xenium.obj), "\n")
```

---

# Part 3: Normalization and Clustering (~10 min)

## SCTransform Normalization

We use `SCTransform` for normalization, which also selects variable features and scales the data in a single step.

```{r sctransform}
# Skip if already computed (check for SCT assay)
if (!"SCT" %in% Assays(xenium.obj)) {
  xenium.obj <- SCTransform(xenium.obj, assay = "Xenium")
} else {
  cat("SCT assay already present, skipping SCTransform.\n")
}
```

## Dimensionality Reduction

```{r dim_reduction}
# PCA (skip if already computed)
if (!"pca" %in% Reductions(xenium.obj)) {
  xenium.obj <- RunPCA(xenium.obj, npcs = 30, features = rownames(xenium.obj))
}
# Elbow plot to determine optimal number of PCs
ElbowPlot(xenium.obj, ndims = 30)
```

```{r umap}
# UMAP (skip if already computed)
if (!"umap" %in% Reductions(xenium.obj)) {
  xenium.obj <- RunUMAP(xenium.obj, dims = 1:30)
}
```

## Clustering

```{r clustering}
# Find neighbors and clusters (skip if already done)
if (!"seurat_clusters" %in% colnames(xenium.obj@meta.data)) {
  xenium.obj <- FindNeighbors(xenium.obj, reduction = "pca", dims = 1:30)
  xenium.obj <- FindClusters(xenium.obj, resolution = 0.3)
}

# How many clusters?
cat("Number of clusters:", length(levels(Idents(xenium.obj))), "\n")
table(Idents(xenium.obj))
```

## Visualize Clusters

```{r umap_plot, fig.width=12, fig.height=5}
# UMAP colored by cluster
p1 <- DimPlot(xenium.obj, reduction = "umap", label = TRUE, repel = TRUE) +
  ggtitle("UMAP - Clusters") + NoLegend()

# Spatial plot colored by cluster
p2 <- ImageDimPlot(xenium.obj, cols = "polychrome", size = 0.5) +
  ggtitle("Spatial - Clusters")

p_clusters <- p1 + p2
p_clusters
save_plot(p_clusters, "02_umap_spatial_clusters", width = 14, height = 6)
```

---

# Part 4: Spatial Visualization (~10 min)

## Marker Gene Expression in Space

Visualize expression of known breast cancer cell type markers in spatial context.

```{r define_markers}
# Define marker genes for breast cancer cell types
markers <- list(
  Epithelial  = c("EPCAM", "KRT19", "KRT8", "KRT18"),
  Immune      = c("PTPRC", "CD3D", "CD68", "MS4A1"),
  Fibroblast  = c("COL1A1", "DCN", "LUM", "FAP"),
  Endothelial = c("PECAM1", "VWF", "CDH5", "ESAM")
)
```

```{r spatial_features, fig.width=12, fig.height=10}
# Spatial feature plots for key markers
# Check which markers are present in the dataset
available_markers <- unlist(markers)
available_markers <- available_markers[available_markers %in% rownames(xenium.obj)]
cat("Available markers:", length(available_markers), "out of", length(unlist(markers)), "\n")

p_spatial_markers <- ImageFeaturePlot(xenium.obj,
                 features = head(available_markers, 4),
                 size = 0.5,
                 cols = c("lightgrey", "red"),
                 max.cutoff = "q95")
p_spatial_markers
save_plot(p_spatial_markers, "03_spatial_markers", width = 12, height = 10)
```

## Dot Plot of Marker Genes

```{r dotplot, fig.width=12, fig.height=6}
# Filter to available markers
available_by_type <- lapply(markers, function(g) g[g %in% rownames(xenium.obj)])
available_by_type <- available_by_type[sapply(available_by_type, length) > 0]

if (length(unlist(available_by_type)) > 0) {
  p_dot <- DotPlot(xenium.obj, features = available_by_type) +
    RotatedAxis() +
    ggtitle("Cell Type Markers by Cluster")
  p_dot
  save_plot(p_dot, "04_dotplot_markers", width = 12, height = 6)
}
```

## Zoom Into a Region

```{r zoom_region, fig.width=12, fig.height=6, eval=FALSE}
# Crop a region of interest for detailed visualization
# Requires the 'sf' package: install.packages("sf")
library(sf)

coords <- GetTissueCoordinates(xenium.obj)
x_range <- range(coords$x)
y_range <- range(coords$y)

# Crop center region (adjust as needed)
x_center <- mean(x_range)
y_center <- mean(y_range)
crop_size <- min(diff(x_range), diff(y_range)) * 0.15

cropped.coords <- Crop(xenium.obj[["fov"]],
                       x = c(x_center - crop_size, x_center + crop_size),
                       y = c(y_center - crop_size, y_center + crop_size),
                       coords = "plot")
xenium.obj[["zoom"]] <- cropped.coords

p_zoom <- ImageDimPlot(xenium.obj, fov = "zoom",
             cols = "polychrome",
             coord.fixed = FALSE,
             axes = TRUE) +
  ggtitle("Zoomed Region")
p_zoom
save_plot(p_zoom, "05_zoom_region", width = 12, height = 6)
```

## Transcript-Level Visualization

Note: Molecule-level visualization requires loading transcripts data (9GB).
To enable this, reload with `LoadXenium(data_path, fov = "fov", segmentations = NULL)`
and ensure sufficient memory.

```{r transcript_viz, eval=FALSE}
# Reload with molecules if memory allows (~60GB+ needed)
# xenium.mol <- LoadXenium(data_path, fov = "fov")
# ImageDimPlot(xenium.mol, fov = "fov",
#              molecules = c("EPCAM", "CD3D", "COL1A1", "PECAM1"),
#              nmols = 20000)
```

---

# Part 5: Cell Type Annotation (~10 min)

## Find Cluster Markers

```{r find_markers}
# Find markers for each cluster
# Load pre-computed markers if available
markers_file <- "figures/top5_markers_per_cluster.csv"
if (file.exists(markers_file)) {
  cat("Loading pre-computed markers...\n")
  cluster.markers <- FindAllMarkers(xenium.obj,
                                    only.pos = TRUE,
                                    min.pct = 0.25,
                                    logfc.threshold = 0.25,
                                    max.cells.per.ident = 500)
} else {
  cluster.markers <- FindAllMarkers(xenium.obj,
                                    only.pos = TRUE,
                                    min.pct = 0.25,
                                    logfc.threshold = 0.25,
                                    max.cells.per.ident = 500)
}

# Top 5 markers per cluster
top5 <- cluster.markers %>%
  group_by(cluster) %>%
  slice_max(n = 5, order_by = avg_log2FC)

knitr::kable(top5[, c("cluster", "gene", "avg_log2FC", "pct.1", "pct.2", "p_val_adj")],
             caption = "Top 5 Markers per Cluster")
```

```{r marker_heatmap, fig.width=14, fig.height=10}
# Heatmap of top markers
top3 <- cluster.markers %>%
  group_by(cluster) %>%
  slice_max(n = 3, order_by = avg_log2FC)

p_heatmap <- DoHeatmap(xenium.obj,
          features = top3$gene,
          cells = sample(ncol(xenium.obj), min(5000, ncol(xenium.obj))),
          size = 3) +
  theme(axis.text.y = element_text(size = 6))
p_heatmap
save_plot(p_heatmap, "06_marker_heatmap", width = 14, height = 10)
```

## Manual Cell Type Annotation

Based on marker gene expression, we can assign cell type labels. Adjust these based on the markers identified above.

```{r annotate, eval=FALSE}
# Example annotation - ADJUST based on your marker analysis results
# Look at your DotPlot and top markers to decide labels

new.cluster.ids <- c(
  "0" = "Epithelial_1",
  "1" = "Epithelial_2",
  "2" = "T_cells",
  "3" = "Fibroblasts",
  "4" = "Macrophages",
  "5" = "B_cells",
  "6" = "Endothelial",
  "7" = "Epithelial_3"
  # Add more as needed based on your cluster count
)

xenium.obj$celltype <- new.cluster.ids[as.character(Idents(xenium.obj))]

# Visualize annotations
ImageDimPlot(xenium.obj, group.by = "celltype",
             cols = "polychrome", size = 0.5) +
  ggtitle("Cell Type Annotations")
```

---

# Part 6: Spatial Analysis (~10 min)

## Niche Analysis

Spatial niches are defined by the local cell type composition around each cell. `BuildNicheAssay()` identifies recurring patterns of cell type neighborhoods.

```{r niche_analysis, eval=FALSE}
# Build niche assay (requires celltype annotation from above)
xenium.obj <- BuildNicheAssay(
  object = xenium.obj,
  fov = "fov",
  group.by = "celltype",
  niches.k = 5,        # number of niches to identify
  neighbors.k = 30     # number of neighbors to consider
)

# Visualize niches alongside cell types
p_celltype <- ImageDimPlot(xenium.obj, group.by = "celltype",
                           size = 0.75, cols = "polychrome",
                           dark.background = FALSE) +
  ggtitle("Cell Types")

p_niche <- ImageDimPlot(xenium.obj, group.by = "niches",
                        size = 0.75,
                        dark.background = FALSE) +
  ggtitle("Spatial Niches") +
  scale_fill_manual(values = c("#442288", "#6CA2EA", "#B5D33D", "#FED23F", "#EB7D5B"))

p_celltype | p_niche
```

```{r niche_composition, eval=FALSE}
# Examine cell type composition of each niche
niche_table <- table(xenium.obj$celltype, xenium.obj$niches)
niche_props <- prop.table(niche_table, margin = 2)

# Heatmap of niche composition
pheatmap::pheatmap(niche_props,
                   cluster_rows = TRUE,
                   cluster_cols = TRUE,
                   main = "Cell Type Composition of Niches",
                   color = colorRampPalette(c("white", "navy"))(100))
```

## Spatially Variable Features

Identify genes that show spatial expression patterns using Moran's I statistic.

```{r spatial_variable, eval=FALSE}
# Find spatially variable features
# This can be slow on large datasets - subset if needed
xenium.sub <- subset(xenium.obj, cells = sample(Cells(xenium.obj), min(10000, ncol(xenium.obj))))

xenium.sub <- FindSpatiallyVariableFeatures(
  xenium.sub,
  assay = "SCT",
  selection.method = "moransi",
  nfeatures = 20
)

# Get top spatially variable genes
top.sv <- SpatiallyVariableFeatures(xenium.sub)
cat("Top spatially variable genes:\n")
print(head(top.sv, 20))
```

---

# Part 7: Advanced Visualization (~Bonus)

## Feature Plots: Spatial vs UMAP

```{r side_by_side, fig.width=15, fig.height=5}
gene_to_plot <- "EPCAM"
if (gene_to_plot %in% rownames(xenium.obj)) {
  p1 <- FeaturePlot(xenium.obj, features = gene_to_plot) + ggtitle(paste(gene_to_plot, "- UMAP"))
  p2 <- ImageFeaturePlot(xenium.obj, features = gene_to_plot,
                         size = 0.5, cols = c("lightgrey", "red")) +
    ggtitle(paste(gene_to_plot, "- Spatial"))
  p_side <- p1 + p2
  p_side
  save_plot(p_side, "07_umap_vs_spatial", width = 15, height = 5)
}
```

## Multiple Marker Spatial Plots

```{r multi_marker_spatial, fig.width=14, fig.height=10}
immune_markers <- c("CD3D", "CD68", "MS4A1", "PTPRC")
immune_markers <- immune_markers[immune_markers %in% rownames(xenium.obj)]

if (length(immune_markers) > 0) {
  p_immune <- ImageFeaturePlot(xenium.obj,
                   features = immune_markers,
                   size = 0.5,
                   cols = c("lightgrey", "darkblue"),
                   max.cutoff = "q95")
  p_immune
  save_plot(p_immune, "08_immune_markers_spatial", width = 14, height = 10)
}
```

## Save the Seurat Object

```{r save_object, eval=FALSE}
saveRDS(xenium.obj, file = "xenium_breast_cancer_WTA_analyzed.rds")
cat("Object saved successfully!\n")
```

---

# Summary

In this workshop, we covered:

| Step | Method | Key Function |
|------|--------|-------------|
| Data Loading | LoadXenium | `LoadXenium()` |
| QC | Violin/Scatter plots | `VlnPlot()`, `FeatureScatter()` |
| Normalization | SCTransform | `SCTransform()` |
| Dim Reduction | PCA + UMAP | `RunPCA()`, `RunUMAP()` |
| Clustering | Graph-based | `FindNeighbors()`, `FindClusters()` |
| Spatial Viz | Seurat spatial | `ImageDimPlot()`, `ImageFeaturePlot()` |
| Markers | Wilcoxon test | `FindAllMarkers()` |
| Niche Analysis | BuildNicheAssay | `BuildNicheAssay()` |
| Spatial Genes | Moran's I | `FindSpatiallyVariableFeatures()` |

## Key Takeaways

- Xenium WTA provides whole-transcriptome spatial data at single-cell resolution
- Seurat v5 natively supports Xenium data loading and analysis
- Spatial context adds biological insight beyond standard scRNA-seq clustering
- Niche analysis reveals tissue microenvironment organization

## Further Resources

- [Seurat Xenium Vignette](https://satijalab.org/seurat/articles/seurat5_spatial_vignette_2)
- [10x Genomics Xenium Documentation](https://www.10xgenomics.com/support/in-situ-gene-expression/documentation)
- [Xenium Explorer](https://www.10xgenomics.com/support/software/xenium-explorer)

---

# Session Info

```{r session_info}
sessionInfo()
```
