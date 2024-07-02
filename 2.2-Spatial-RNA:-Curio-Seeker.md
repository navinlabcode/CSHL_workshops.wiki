# Use code in *(2.1 Spatial RNA: Visium)* to analysis Brain data

### Data:
Data is download from Curio Bioscience
[The Curio Seeker bioinformatics pipeline report](https://www.dropbox.com/scl/fi/ayb2tjoylks80furw0l61/Example_Report.html?rlkey=goeiyeg54h9gcwlcn0vlcz864&st=oh2alpel&dl=0)

#### Activate your Conda environment named 'course4.3' on Linux
```Linux
conda activate course4.3
```
#### Open RStudio on Linux
```Linux
open -na Rstudio
```

#### R code

```R
# Set the library path
# The required packages have already been installed. 
.libPaths("~/VisiumLibrary")
```

```R
# Specify the working directory
your_working_dir <- "/Users/admin/Desktop/CSHL_2024/Curio_Brain_downsample/your_working_folder/"
# Set Working Directory
setwd(your_working_dir)
```

```R
# Load necessary packages 
suppressPackageStartupMessages({
    library(hdf5r)
    library(Seurat)
    library(dplyr)
    library(RColorBrewer)
    library(CellTrek)
    library(ggplot2)
    library(spacexr)
    library(paletteer)
})
# Check Seurat version
packageVersion("Seurat")

```

```R

# Path to the raw output from the Curio Seeker bioinformatics pipeline
Brain_10X10_Path <- "/Users/admin/Desktop/CSHL_2024/Curio_Brain_downsample/Mouse_brain_10by10_seurat.rds"

# Path to the downsampled smaller dataset
Brain_subset_Path <- "/Users/admin/Desktop/CSHL_2024/Curio_Brain_downsample/Brain_subset.rds"

# Path to the Brain SC V4_obj
Brain_SC_Path <- "/Users/admin/Desktop/CSHL_2024/Curio_Brain_downsample/your_working_folder/MouseBrain_snRNA_V4_obj.rds"

# Path to the Processed Brain ST data
Processed_filtered_Brain_Path <-"/Users/admin/Desktop/CSHL_2024/Curio_Brain_downsample/your_working_folder/Processed_filtered_Brain.rds"
```

```R
# cluster from Curio Seeker bioinformatics pipeline
DimPlot(Brain_10X10)
```
<img width="556" alt="image" src="https://github.com/navinlabcode/CSHL_workshops/assets/103017252/0332a8b2-d4e6-4f11-9014-b508b8b8659b">


```R
# cluster from Curio Seeker bioinformatics pipeline
SpatialDimPlot(Brain_10X10, pt.size.factor = 0.5)
```
<img width="649" alt="image" src="https://github.com/navinlabcode/CSHL_workshops/assets/103017252/0c70e32e-bee8-43ed-a7ca-c658dbc03d3d">


```R
# cluster from Curio Seeker bioinformatics pipeline
SpatialFeaturePlot(Brain_10X10, features = c('log10_nFeature_RNA','log10_nCount_RNA'), pt.size.factor = 0.5)
```
<img width="1009" alt="image" src="https://github.com/navinlabcode/CSHL_workshops/assets/103017252/83d65230-2d50-4586-a100-b70838d6f120">

#### Note: Using 'Brain_subset <- subset(x = Brain_10X10, downsample = 2000)' may result in memory limit errors.
#### Instead, let's read the pre-saved subset object.
```R
# Remove the raw data object to free up memory
rm(Brain_10X10)
```

```R
# Code used for reproducibility to create the subset ** set.seed(123)  **
# Code used to downsample 1000 cells per identity class ** Brain_subset <- subset(x = Brain_10X10, downsample = 2000) **
# Code used save the subset ** saveRDS(Brain_subset, file = 'Brain_subset.rds') **
```

##### Load data
```R
# Read the subset
Brain_subset <- readRDS(Brain_subset_Path) 
# Check object (52581 spots)
Brain_subset
```

<img width="481" alt="image" src="https://github.com/navinlabcode/CSHL_workshops/assets/103017252/1c88dbcf-ae7f-4db2-ba1b-c96b39483808">

```R
# Check the metadata 
head(Brain_subset@meta.data)
```
<img width="1228" alt="image" src="https://github.com/navinlabcode/CSHL_workshops/assets/103017252/038b05e8-72d1-44e9-89df-e85344e8d900">


```R
# Visualize the number of transcripts per spot.
Brain_subset@meta.data %>% 
  ggplot(aes( x=nCount_RNA, fill= 'orig.ident')) + 
  geom_density(alpha = 0.2) + 
  scale_x_log10() + 
  theme_classic() +
  ylab("Cell density") +
  geom_vline(xintercept = 200)+NoLegend()
```
<img width="486" alt="image" src="https://github.com/navinlabcode/CSHL_workshops/assets/103017252/5a763191-d889-49f0-b36d-22dcf7ebf059">

```R
# Then you can tell the differences between our DCIS and Brain data
Brain_subset@meta.data %>% 
  ggplot(aes(x = nCount_RNA, fill = orig.ident)) + 
  geom_density(alpha = 0.2) + 
  scale_x_log10() + 
  theme_classic() +
  ylab("Cell density") +
  geom_vline(xintercept = 50, color = "blue") +
  geom_vline(xintercept = 200, color = "red", linetype = "dashed") +
  NoLegend()
```
<img width="483" alt="image" src="https://github.com/navinlabcode/CSHL_workshops/assets/103017252/6a460c06-7312-4b4e-9252-6442f729b901">


```R

# Visualize the distribution of genes detected per spot.
Brain_subset@meta.data  %>% 
  ggplot(aes( x=nFeature_RNA, fill= 'orig.ident')) + 
  geom_density(alpha = 0.2) + 
  scale_x_log10() + 
  theme_classic() +
  ylab("Cell density")  +
  geom_vline(xintercept = 50, color = "blue") +
  geom_vline(xintercept = 200, color = "red", linetype = "dashed") +
  NoLegend()
```
<img width="482" alt="image" src="https://github.com/navinlabcode/CSHL_workshops/assets/103017252/7389efb2-c093-4ba3-9f24-61e31dbdce4b">


```R
# Visualize the overall complexity of the gene expression by visualizing the genes detected per UMI
Brain_subset@meta.data %>%
  ggplot(aes(x=log10GenesPerUMI, fill= 'orig.ident')) +
  geom_density(alpha = 0.2) +
  theme_classic() +
  ylab("Cell density") +
  geom_vline(xintercept = 0.8, color = "blue")  +
  NoLegend()

```
<img width="482" alt="image" src="https://github.com/navinlabcode/CSHL_workshops/assets/103017252/1c1b26f6-b6c2-421b-b206-9d2b5821d529">


```R
# Visualize the Mitochondrial counts ratio
Brain_subset@meta.data %>%
  ggplot(aes(x=percent.mt, fill= 'orig.ident')) +
  geom_density(alpha = 0.2) +
  theme_classic() +
  ylab("Cell density") +
  geom_vline(xintercept = 0.15, color = "red", linetype = "dashed")+
  NoLegend()

```
<img width="479" alt="image" src="https://github.com/navinlabcode/CSHL_workshops/assets/103017252/e424d97d-fa90-48ec-a13a-87976c582b31">

```R
# Filtering
filtered_Brain <- subset(x = Brain_subset, 
                         subset= (nCount_RNA >= 50) & 
                           (nFeature_RNA >= 50) & 
                           (log10GenesPerUMI > 0.80))
# Check object 
filtered_Brain
```
<img width="446" alt="image" src="https://github.com/navinlabcode/CSHL_workshops/assets/103017252/6e3be1ec-1868-42a5-ae70-021b92dead7d">

```R
# Check the X y information in the ST object
# Check SPATIAL xy information
head(filtered_Brain@reductions$SPATIAL@cell.embeddings)
ggplot(filtered_Brain@reductions$SPATIAL@cell.embeddings, aes(x=SPATIAL_1, y=SPATIAL_2)) +
  geom_point(size=0.5 ,color= '#3585A6')

```
<img width="582" alt="image" src="https://github.com/navinlabcode/CSHL_workshops/assets/103017252/eae1886f-c77b-45ce-9e55-aac02e916303">

```R
# Normalization and runPCA
DefaultAssay(filtered_Brain) = 'RNA'
filtered_Brain <- NormalizeData(filtered_Brain, assay='RNA') %>% 
  FindVariableFeatures() %>% 
  ScaleData(features=rownames(filtered_Brain))

filtered_Brain <- RunPCA(filtered_Brain, features=VariableFeatures(filtered_Brain),
                         verbose = F)
# ElbowPlot
ElbowPlot(filtered_Brain, ndims = 50) 
```
<img width="382" alt="image" src="https://github.com/navinlabcode/CSHL_workshops/assets/103017252/f8c5ade7-4965-4fce-8f93-16ddd8d9d1fd">

```R
# RunUMAP
filtered_Brain <- FindNeighbors(filtered_Brain, reduction='pca', dims = 1:25)
filtered_Brain <- FindClusters(filtered_Brain, resolution = 0.1)
filtered_Brain <- RunUMAP(filtered_Brain, dims = 1:25)

# We can then visualize the results of the clustering in UMAP space. 
plot1 <- DimPlot(filtered_Brain, label = T,reduction = "umap", 
                 cols=colorRampPalette(brewer.pal(12,"Paired"))(16))
plot1
```
<img width="627" alt="image" src="https://github.com/navinlabcode/CSHL_workshops/assets/103017252/50c60954-b089-4357-a10c-70107ee0d678">


```R
# We can then visualize the results of the clustering in the spatial coordinate space. 
SpatialDimPlot(filtered_Brain, label = F, pt.size.factor = 0.5)
```
<img width="669" alt="image" src="https://github.com/navinlabcode/CSHL_workshops/assets/103017252/74cf19dc-d832-4370-9ef8-e3e3d72ff778">

```R
# Improve UMAP
xy_df  <- data.frame(rowname = rownames(  filtered_Brain@reductions$SPATIAL@cell.embeddings), 
                             x = filtered_Brain@reductions$SPATIAL@cell.embeddings[, 'SPATIAL_1'],
                             y = filtered_Brain@reductions$SPATIAL@cell.embeddings[, 'SPATIAL_2']
)
head(xy_df)
```
<img width="387" alt="image" src="https://github.com/navinlabcode/CSHL_workshops/assets/103017252/489f613f-d2bb-4e4d-93c3-058e52f6e30c">


```R
# Extract the seurat_clusters column while keeping the row names
cluster_df <- data.frame(rowname = rownames(filtered_Brain@meta.data), 
                         seurat_clusters = filtered_Brain@meta.data[, 'RNA_snn_res.0.1'])

head(cluster_df)
```
<img width="277" alt="image" src="https://github.com/navinlabcode/CSHL_workshops/assets/103017252/496b496f-a940-4020-9c8d-b1921d9b363c">


```R
merged_df <- left_join(xy_df,cluster_df, by='rowname' )
head(merged_df)

```
<img width="392" alt="image" src="https://github.com/navinlabcode/CSHL_workshops/assets/103017252/3596fd07-18bb-4a19-990a-0a62025448f0">


```R
# plot
ggplot(merged_df, aes(x = x, y = y, color = as.factor(seurat_clusters))) +
  geom_point(size = 0.5, shape = 16, alpha = 1) +  
  scale_color_manual(values = colorRampPalette(brewer.pal(12, "Paired"))(28),
                     name = "Clusters") +
  theme_minimal() +
  guides(color = guide_legend(override.aes = list(size = 3)))  # Increase legend key size
```
<img width="611" alt="image" src="https://github.com/navinlabcode/CSHL_workshops/assets/103017252/30101d48-435e-4aab-abae-77a7e7e94a1d">


```R
# Find marker genes
filtered_Brain_markers <- FindAllMarkers(filtered_Brain, only.pos = T)
filtered_Brain_top5 <- filtered_Brain_markers %>% 
  group_by(cluster) %>% 
  top_n(n=5,wt=avg_log2FC)
# check the filtered_Brain_top10
filtered_Brain_top5
```
<img width="469" alt="image" src="https://github.com/navinlabcode/CSHL_workshops/assets/103017252/0b447c1f-ee93-4bb4-b72e-3105dcfb18e9">


```R
# Heatmap visualize
plot1 <- DoHeatmap(filtered_Brain,
                   features = filtered_Brain_top5$gene, 
                   group.colors = colorRampPalette(brewer.pal(12,"Paired"))(16))
plot1
```
<img width="932" alt="image" src="https://github.com/navinlabcode/CSHL_workshops/assets/103017252/c3870491-3dac-4cfa-9cc0-bcd83c0936a3">


```R
# Dot plot visualization
# cols = "RdBu" sets the color scheme to a red-to-blue gradient
plot2 <- DotPlot(object = filtered_Brain, 
                 features = unique(filtered_Brain_top5$gene),
                 col.min = -2,
                 col.max = 1,
                 cols = "RdBu") + 
  theme(axis.text.x = element_text(angle = 90, hjust = 1))
plot2
```
<img width="1520" alt="image" src="https://github.com/navinlabcode/CSHL_workshops/assets/103017252/85ec7c0b-ec8a-49b6-9754-4b07dc635593">

```R
# Check marker genes for Glutamatergic neuron
plot1 <- SpatialFeaturePlot(filtered_Brain, features = c('Slc17a7'), pt.size.factor = 1)+
  scale_fill_gradientn(colors = c('white', '#FF0033'))
# Check marker genes for GABAergic neuron
plot2 <-SpatialFeaturePlot(filtered_Brain, features = c('Slc32a1'), pt.size.factor = 1)+
  scale_fill_gradientn(colors = c('white', '#FF0033'))
plot1|plot2
```
<img width="1289" alt="image" src="https://github.com/navinlabcode/CSHL_workshops/assets/103017252/f3eef4db-1a36-4df8-8da7-838bf7727652">


```R
# Check marker gene for Cluster 0
filtered_Brain_top5[filtered_Brain_top5$cluster == '0',]$gene
```
<img width="512" alt="image" src="https://github.com/navinlabcode/CSHL_workshops/assets/103017252/d30c56fd-814b-44b5-ad01-df7250d9ca3e">

```R
# Check marker gene for Cluster 4
filtered_Brain_top5[filtered_Brain_top5$cluster == '4',]$gene
```
<img width="468" alt="image" src="https://github.com/navinlabcode/CSHL_workshops/assets/103017252/b5d682eb-7e87-4967-a845-9abceab2c304">


```R
# Check marker gene for Cluster 4
filtered_Brain_top5[filtered_Brain_top5$cluster == '4',]$gene

# Check gene expression spatially
p1 <- SpatialFeaturePlot(filtered_Brain, features = "Vxn", pt.size.factor = 1) +
  scale_fill_gradientn(colors = c('white', '#FF0033')) +
  theme(legend.position = "right")

p2 <- SpatialFeaturePlot(filtered_Brain, features = "Prkcd", pt.size.factor = 1) +
  scale_fill_gradientn(colors = c('white', '#FF0033')) +
  theme(legend.position = "right")

p1|p2
```
<img width="1277" alt="image" src="https://github.com/navinlabcode/CSHL_workshops/assets/103017252/c4a3f5eb-e21b-4e70-ad4c-ebe92fbb76e3">


```R
# Visualize Spatial cluster
plot1 <- SpatialDimPlot(filtered_Brain, pt.size.factor = 1, 
                        cells.highlight = WhichCells(filtered_Brain, idents =c( '0')),
                        cols.highlight = c("#00F5FF","white"))+ggtitle('Cluster 0 Highlighted' )+NoLegend()
plot2 <-SpatialDimPlot(filtered_Brain, pt.size.factor = 1, 
                       cells.highlight = WhichCells(filtered_Brain, idents =c( '4')),
                       cols.highlight = c("#FF0C00","white"))+ggtitle('Cluster 4 Highlighted' )+NoLegend()
plot1|plot2

```
<img width="1280" alt="image" src="https://github.com/navinlabcode/CSHL_workshops/assets/103017252/796afbe2-feff-415e-8bc8-87a95b3afda4">


```R

# Visualize nCount_RNA and nFeature_RNA in each cluster
plot1 <- VlnPlot(filtered_Brain, 
                 features = c("nCount_RNA", "nFeature_RNA"),
                 pt.size = 0, 
                 cols = colorRampPalette(brewer.pal(12,"Paired"))(16))
plot1

```
<img width="1334" alt="image" src="https://github.com/navinlabcode/CSHL_workshops/assets/103017252/eec1da44-7a98-4eda-88dd-5cd140bbc43f">

```R
# FindSpatiallyVariableFeatures
# Downsample to avoid Error: vector memory exhausted (limit reached)
filtered_Brain_V2 <- FindSpatiallyVariableFeatures(subset(x = filtered_Brain, downsample = 100),
                                                   assay = "RNA",
                                                   features = VariableFeatures(filtered_Brain)[1:100],
                                                   selection.method = "moransi")


# Access the meta.features data frame
meta_features <- filtered_Brain_V2[["RNA"]]@meta.features
meta_features <- meta_features[!is.na(meta_features$moransi.spatially.variable.rank),]
# Arrange features based on moransi.spatially.variable.rank
ranked_features <- meta_features %>%
  arrange(moransi.spatially.variable.rank)
head(ranked_features)
```
<img width="1138" alt="image" src="https://github.com/navinlabcode/CSHL_workshops/assets/103017252/92bd6a94-a035-4006-9996-85766196ab50">

```R
# Visualize the expression of the top 6 features identified by this measure.
SpatialFeaturePlot(filtered_Brain, 
                   features = rownames(ranked_features)[1:3],
                   pt.size.factor = 1,
                   ncol = 3)& scale_fill_gradientn(colors = c('white', '#FF0033')) 
```
<img width="1402" alt="image" src="https://github.com/navinlabcode/CSHL_workshops/assets/103017252/7da8ef7a-8015-4ebd-aa27-bc9b900ddbfa">


```R
# Save the intermediate file for future use.
saveRDS(filtered_Brain, file = 'Processed_filtered_Brain.rds')
```
#### Check scRNA-seq object
Note: reference data is form [10X_Brain_SC](https://www.10xgenomics.com/datasets/5k-adult-mouse-brain-nuclei-isolated-with-chromium-nuclei-isolation-kit-3-1-standard)
<br> Our group makes annotations based on gene expression profiles.
```R
# Load
Brain_SC <- readRDS(Brain_SC_Path)
Brain_SC
unique(Idents(Brain_SC))
```
<img width="1147" alt="image" src="https://github.com/navinlabcode/CSHL_workshops/assets/103017252/adfd8d66-2e85-4bba-aba5-03c28be32130">

```R
# Check scRNA data UMAP
plot1 <- DimPlot(Brain_SC, 
                 label = T,
                 repel = T,
                 cols = colorRampPalette(brewer.pal(12,"Paired"))(11))
plot1
```
<img width="695" alt="image" src="https://github.com/navinlabcode/CSHL_workshops/assets/103017252/14d8a300-419f-4f4a-8247-f41142a0b782">

#### Seurat label transfer
```R
# Perform label transfer
DCIS_anchors <- FindTransferAnchors(reference = Brain_SC, query = filtered_Brain)
# Transfer data and assign predictions
DCIS_predictions.assay <- TransferData(anchorset = DCIS_anchors, 
                                       refdata = Brain_SC$Annotation, 
                                       prediction.assay = TRUE,
                                       weight.reduction = filtered_Brain[["pca"]], 
                                       dims = 1:30)
filtered_Brain[["predictions"]] <- DCIS_predictions.assay
DefaultAssay(filtered_Brain) <- "predictions"

# Check the updated object
filtered_Brain@assays$predictions@data[,1:3]
```
<img width="471" alt="image" src="https://github.com/navinlabcode/CSHL_workshops/assets/103017252/c3e13efd-a601-40f0-8198-135426ce78d2">

```R
# Visualize cancer cells spatially

plot1 <- SpatialFeaturePlot(filtered_Brain, 
                            features = c("Glutamatergic-1",
                                         "GABAergic-9",
                                         "Astrocytes-4" ), 
                            pt.size.factor = 1,
                            ncol = 3)& scale_fill_gradientn(colors = c('white', '#FF0033')) 

plot1

```
<img width="1446" alt="image" src="https://github.com/navinlabcode/CSHL_workshops/assets/103017252/8146c57d-f2a4-4ca8-aa4e-d8b168675b0a">

