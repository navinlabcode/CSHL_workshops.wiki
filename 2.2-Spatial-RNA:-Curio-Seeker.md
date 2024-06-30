# Mouse Brain Curio Seeker Data Analysis Workflow

In this part, we will focus on the *Curio Mouse Brain data*, which is generated with the Curio Seeker platform. 
<br /> The Curio Seeker platform is designed for high-resolution (10μm) spatial transcriptomics, providing detailed insights into gene expression patterns within tissue samples.
<br /> Working with high-resolution data in spatial transcriptomics can be both computationally intensive and time-consuming. 
<br /> To manage this more efficiently, we will downsample a smaller dataset in this workshop.

### Data:
Data is download from Curio Bioscience
[The Curio Seeker bioinformatics pipeline report](https://www.dropbox.com/scl/fi/ayb2tjoylks80furw0l61/Example_Report.html?rlkey=goeiyeg54h9gcwlcn0vlcz864&st=oh2alpel&dl=0)
### Note: 
a: The spatial analysis covered in **2.1 Spatial RNA: Visium** can also be applied to the Curio Brain data.
<br />b: Both Seurat 4 and Seurat 5 can be used here.
<br />c: CellTrek is compatible with Seurat 4. 
<br />d: Seurat 5 contains new functions, such as **sketch**. <br /> The sketch function generates a "sketch" of the dataset that retains the overall structure and main features while being smaller and easier to handle.

### Major steps covered in part1 
**1. Filtering:** <br /> The Curio Seeker platform is a sequence-based method, so areas without tissue coverage are still retained. <br /> We can check the distribution of `nFeature_RNA`, `nCount_RNA` and `log10GenesPerUMI` to filter and keep only biologically meaningful areas. Feel free to try different thresholds, as they may vary between tissues.

**2. Dimensionality reduction and Clustering** 



Other references: <br /> - [Seurat Visium HD Analysis Vignette](https://satijalab.org/seurat/articles/visiumhd_analysis_vignette) <br /> - [Curio Mouse Brain Data](https://curiobioscience.com/example-data/) 

# Curio Mouse Brain Data Part 1 
<br /> (Ping Xu)

### In the following section, we will use Seurat version 5
### Feel free to try the raw output from the Curio Seeker bioinformatics pipeline with the analysis covered in **2.1 Spatial RNA: Visium**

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
# Specify the path to the data directory and set the working directory
your_working_dir <- "/Users/admin/Desktop/CSHL_2024/Curio_Brain_downsample/your_working_folder"
# Set the working directory to the specified path
setwd(your_working_dir)

# Path to the raw output from the Curio Seeker bioinformatics pipeline
Brain_10X10_Path <- "/Users/admin/Desktop/CSHL_2024/Curio_Brain_downsample/Mouse_brain_10by10_seurat.rds"

# Path to the downsampled smaller dataset
Brain_subset_Path <- "/Users/admin/Desktop/CSHL_2024/Curio_Brain_downsample/Brain_subset.rds"

# Path to the filtered data after quality control (QC)
filtered_Brain_Path <- "/Users/admin/Desktop/CSHL_2024/Curio_Brain_downsample/filtered_Brain_sketched.rds"

```

```R
# Load necessary packages 
suppressPackageStartupMessages({
 library(SeuratObject)
 library(Seurat)
 library(SeuratWrappers)
 library(patchwork)  
 library(RColorBrewer) 
 library(dplyr)  
 library(ggplot2)
})
# Check Seurat version
packageVersion("Seurat")
# ‘5.1.0’
```

```R
# Load Curio Seeker data
Brain_10X10 <- readRDS(Brain_10X10_Path) 
# Check the Brain_10X10 details
Brain_10X10
head(Brain_10X10@meta.data)
```
<img width="446" alt="image" src="https://github.com/navinlabcode/CSHL_workshops/assets/103017252/db47faaa-30a3-4be7-b7d8-b8ea121a967b">
<img width="1011" alt="image" src="https://github.com/navinlabcode/CSHL_workshops/assets/103017252/1a0b6555-e30b-433b-af98-fefdb4e1e308">


```R
# Visualize the number of transcripts per cell
Brain_10X10@meta.data %>% 
  ggplot(aes( x=nCount_RNA, fill= 'orig.ident')) + 
  geom_density(alpha = 0.2) + 
  scale_x_log10() + 
  theme_classic() +
  ylab("Cell density") +
  geom_vline(xintercept = 50)
```
<img width="415" alt="image" src="https://github.com/navinlabcode/CSHL_workshops/assets/103017252/fdca0159-e946-43c2-9db1-1f20762b9d0c">


```R
# Visualize the distribution of genes detected per cell
Brain_10X10@meta.data  %>% 
  	 ggplot(aes( x=nFeature_RNA, fill= 'orig.ident')) + 
  geom_density(alpha = 0.2) + 
  scale_x_log10() + 
  theme_classic() +
  ylab("Cell density") +
  geom_vline(xintercept = 50)
```
<img width="413" alt="image" src="https://github.com/navinlabcode/CSHL_workshops/assets/103017252/4b1da3d8-0593-4686-9b3c-35cc65ce8ab2">


```R
# Add number of genes per UMI for each cell to metadata
Brain_10X10$log10GenesPerUMI <- log10(Brain_10X10$nFeature_RNA) / log10(Brain_10X10$nCount_RNA)
# Visualize the overall complexity of the gene expression by visualizing the genes detected per UMI
Brain_10X10@meta.data %>%
  ggplot(aes(x=log10GenesPerUMI, fill= 'orig.ident')) +
  geom_density(alpha = 0.2) +
  theme_classic() +
  ylab("Cell density") +
  geom_vline(xintercept = 0.80)
```
<img width="411" alt="image" src="https://github.com/navinlabcode/CSHL_workshops/assets/103017252/90b813ed-cd3f-43ed-b11a-facd5bc8bc3a">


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
# Read the subset
Brain_subset <- readRDS(Brain_subset_Path) 
# Check object (52581 spots)
Brain_subset
```
<img width="419" alt="image" src="https://github.com/navinlabcode/CSHL_workshops/assets/103017252/73d96330-54dd-4927-9cd8-f1e3807dc634">

```R
# Check SPATIAL xy information
head(Brain_subset@reductions$SPATIAL@cell.embeddings)
ggplot(Brain_subset@reductions$SPATIAL@cell.embeddings, aes(x=SPATIAL_1, y=SPATIAL_2)) +
  geom_point(size=0.5 ,color= '#3585A6')

```
<img width="582" alt="image" src="https://github.com/navinlabcode/CSHL_workshops/assets/103017252/3b297286-55d4-4eb9-aafe-c9277a5f49d5">


```R
# Filtering
filtered_Brain <- subset(x = Brain_subset, 
                          subset= (nCount_RNA >= 50) & 
                            (nFeature_RNA >= 50) & 
                            (log10GenesPerUMI > 0.80))
# Check object 
filtered_Brain
```
<img width="838" alt="image" src="https://github.com/navinlabcode/CSHL_workshops/assets/103017252/5ed4a522-34b5-4549-8d75-ec844385a981">



### Normalization

Utilize the `sketch` Function: <br /> The `sketch` function generates a "sketch" of the dataset that retains the overall structure and main features while being smaller and easier to handle. <br /> **Initial Data Exploration:** Users can create a sketch of the dataset to quickly generate plots and perform initial analyses. <br /> **Efficiency:** By using a smaller subset of the data, users can test different parameters and analysis pipelines more efficiently before applying them to the full dataset. <br /> **Accuracy:** As described in [Hao et al.](https://www.nature.com/articles/s41587-023-01767-y) and [Hie et al.](https://www.sciencedirect.com/science/article/pii/S2405471219301528), sketch-based analyses aim to 'subsample' large datasets in a way that preserves rare populations.

```R
# Normalization
Assays(filtered_Brain)
DefaultAssay(filtered_Brain) <- "RNA"
filtered_Brain <- NormalizeData(filtered_Brain)
filtered_Brain <- FindVariableFeatures(filtered_Brain)
filtered_Brain <- ScaleData(filtered_Brain)

# Utilize the `sketch` Function:
# We select 10000 cells and create a new 'sketch' assay
filtered_Brain <- SketchData(
  object = filtered_Brain,
  ncells = 10000,
  method = "LeverageScore",
  sketched.assay = "sketch"
)

# Switch analysis to sketched cells
DefaultAssay(filtered_Brain) <- "sketch"

# Perform clustering workflow
filtered_Brain <- FindVariableFeatures(filtered_Brain)
filtered_Brain <- ScaleData(filtered_Brain)
filtered_Brain <- RunPCA(filtered_Brain, assay = "sketch", reduction.name = "pca.sketch")
# Elbow Plot
ElbowPlot(filtered_Brain, ndims = 50) 
```
<img width="441" alt="image" src="https://github.com/navinlabcode/CSHL_workshops/assets/103017252/e92b149b-1cfb-4350-a75e-bff8dabe25bc">

Projection: <br /> The cluster labels and dimensional reductions (PCA and UMAP) learned from the sketched cells can be projected onto the entire dataset using the `ProjectData` function.

```R
# Get UMAP in 'sketch' assay
filtered_Brain <- FindNeighbors(filtered_Brain, assay = "sketch", reduction = "pca.sketch", dims = 1:25)
filtered_Brain <- FindClusters(filtered_Brain, cluster.name = "seurat_cluster.sketched", resolution = 1)
filtered_Brain <- RunUMAP(filtered_Brain, reduction = "pca.sketch", reduction.name = "umap.sketch", return.model = T, dims = 1:25)
# Projection
filtered_Brain <- ProjectData(
  object = filtered_Brain,
  assay = "RNA",
  full.reduction = "full.pca.sketch",
  sketched.assay = "sketch",
  sketched.reduction = "pca.sketch",
  umap.model = "umap.sketch",
  dims = 1:50,
  refdata = list(seurat_cluster.projected = "seurat_cluster.sketched")
)
# Code used to save the rds file   ** saveRDS(filtered_Brain, file = 'filtered_Brain_sketched.rds') **
```


```R

DefaultAssay(filtered_Brain) <- "sketch"
Idents(filtered_Brain) <- filtered_Brain$seurat_cluster.sketched
p1 <- DimPlot(filtered_Brain, reduction = "umap.sketch", label = F) + ggtitle("Sketched clustering") + theme(legend.position = "bottom")
# switch to full dataset
DefaultAssay(filtered_Brain) <- "RNA"
Idents(filtered_Brain) <- filtered_Brain$seurat_cluster.projected
p2 <- DimPlot(filtered_Brain, reduction = "full.umap.sketch", label = F) + ggtitle("Projected clustering (full dataset)") + theme(legend.position = "bottom")

p1 | p2
```
<img width="831" alt="image" src="https://github.com/navinlabcode/CSHL_workshops/assets/103017252/db04c6c8-98ad-41ff-8e3f-28a5b93b0a62">


```R
SpatialDimPlot(filtered_Brain, label = F, pt.size.factor = 0.5)
```
<img width="422" alt="image" src="https://github.com/navinlabcode/CSHL_workshops/assets/103017252/c6accb49-39ff-4733-87c6-c7c48dfe0049">


```R
Idents(filtered_Brain) <- filtered_Brain$seurat_cluster.projected
cells <- CellsByIdentities(filtered_Brain, idents = c(1, 2, 3, 5))
p1 <- SpatialDimPlot(filtered_Brain,
                     cells.highlight = cells[setdiff(names(cells), "NA")],
                     cols.highlight = c("#F100F1", "#ECEFF1"), facet.highlight = T, 
                     combine = T,
                     pt.size.factor = 1
) + NoLegend()

p1
```

<img width="604" alt="image" src="https://github.com/navinlabcode/CSHL_workshops/assets/103017252/3050f66b-eb05-4968-a2d8-c504df259991">






# Curio Mouse Brain Data Part 2 
<br /> (Aatish Thennavan)

In this part, we will analyze single cell and spatial regions of biological relevance through clustering and annotations

**3. Find Gene Expression Markers for Each Cluster:** <br /> Identify markers that distinguish different cell clusters within the dataset. In this tutorial, we create a new object with a downsampled set of 1,000 cells to quickly check the marker genes. Feel free to find marker genes in the full dataset as well.

**4. Identify Spatially-Defined Tissue Domains:** <br /> BANKSY (Bayesian Annotation of Spatial Transcriptomics with Sequences) is a package used to identify and annotate spatial domains within tissue samples.<br /> SpatialPCA is a spatially aware dimension reduction method that aims to infer a low dimensional representation of the gene expression data in spatial transcriptomics.


```{r setup, include=FALSE}
library(dygraphs)
library(flexdashboard)
knitr::opts_chunk$set(
  cache = TRUE,
  cache.lazy = FALSE,
  tidy = TRUE,
  autodep=TRUE
)
# Define the package install path
library(klippy)
```

```{r klippy, echo=FALSE, include=TRUE}
klippy::klippy('')
```

```{r, class.source='klippy'}
# Load necessary packages 
suppressPackageStartupMessages({
 library(knitr)
 library(SeuratObject)
 library(Seurat)
 library(SeuratWrappers)
 library(patchwork)  
 library(RColorBrewer) 
 library(dplyr)  
 library(ggplot2)
 library(Banksy) #For R version 4.4
 library(SpatialPCA)
 library(spacexr)
})
# Check Seurat version (This tutorial will require Seurat version 5 and R version 4.4)
packageVersion("Seurat")

```

```{r , class.source='klippy'}
## Set Working Directory
your_working_dir <- "/volumes/USR1/pingxu/CSHL_course_2024_Summer/Spatial_transcriptomics/"
setwd(your_working_dir)
```

```{r , class.source='klippy'}
# Read Curio Seeker data created from the previous tutorial
filtered_Brain_sketched <- readRDS("/volumes/USR1/pingxu/CSHL_course_2024_Summer/Spatial_transcriptomics/filtered_Brain_sketched.rds")

# Downsample the Brain_10x10 to make downstream analysis faster
object_subset <- subset(filtered_Brain_sketched, cells = Cells(filtered_Brain_sketched[["sketch"]]), downsample = 1000)

```

### Identifying top genes for each cluster to identify cell types

```{r, class.source='klippy', fig.height=4,fig.width=6}
# Compare each cell type vs all of the rest
markers <- FindAllMarkers(object_subset, assay = "sketch", only.pos = TRUE)
# Plotting gene markers for each cluster
DefaultAssay(object_subset) <- "sketch"
Idents(object_subset) <- "seurat_cluster.projected"

markers %>%
group_by(cluster) %>%
dplyr::filter(avg_log2FC > 1) %>%
slice_head(n = 5) %>%
ungroup() -> top5
object_subset <- ScaleData(object_subset, assay = "sketch", features = top5$gene)
p <- DoHeatmap(object_subset, assay = "sketch", features = top5$gene, size = 2.5) + theme(axis.text = element_text(size = 5.5)) + NoLegend()
p

#We can order clusters by similarity and then plot the heatmap
object_subset <- BuildClusterTree(object_subset, assay = "sketch", reduction = "full.pca.sketch", reorder = T)
p <- DoHeatmap(object_subset, assay = "sketch", features = top5$gene, size = 2.5) + theme(axis.text = element_text(size = 5.5)) + NoLegend()
p
```
**Heatmap of Top 5 genes defining spatial clusters**
![Top10heatmap_notordered](https://github.com/AThennavan/CSHL_workshops/assets/124947246/20ca0ca8-9b6a-4865-9283-e11b8e8832cf)

```{r, class.source='klippy', fig.height=4,fig.width=6}
# Highlighting specific cell types based on specific marker/ canonical genes
# A curated list of relevant brain cell types and the genes that define them
# Neural
Neural_genes <- c("Cadm2","Pcdh9","Syt1","Dlg2","Dlgap1","Negr1", "Fgf14")
# Oligodendrocyte
Oligo_genes <- c("Mbp","Plp1","Cnp","Mag","Mobp", "Olig1", "Mal") 
# Astrocytes
Astro_genes <- c("Slc39a12","Ntsr2","Fgfr3", "Bcan", "Aqp4", "Gfap") 
# Microglial 
Microglial_genes <- c("Hexb","C1qa","C1qb", "C1qc", "Csf1r", "Ctss") 
# Purkinje
Purkinje_genes <- c("Auts2","Foxp2","Ebf1","Grid2", "Dner", "Khdrsb2") 
# Ependymal
Ependymal_genes <- c("Dynlrb2","Tmem212","Rsph1","Foxj1", "Rarres2", "Tmem47")
# Hypendymal
Hypendymal_genes <- c("Rmst","Epha7","Zfhx4", "Efnb3", "Zic4", "Wls")
# Choroid 
Choroid_genes <- c("Rbm47","Htr2c","Enpp2", "Ttr", "Fras1", "Glis3")
#Endothelial Mural
Mural_genes <- c("Adap2","Pdgfrb","Pde8b", "Myo1b", "Rbpms", "Dlc1")
#Endothelial Stalk
Stalk_genes <- c("Slco1a4", "Adgrl4", "Abcg2", "Nostrin", "Cldn5", "Ptprb")

# Granular neuron types - Location (Suggest to just use Cerbral cortex, thalamus and hypothalamus markers)
# Cerebellar granule cell - Cerebellum
CBgranular_genes <- c("Kcnd2","Grik2","Fgf14", "Chn2", "Tenm1", "Olfm3", "Astn2") #Not present in this section
# Cerebellar golgi cell - Cerebellum
CBgolgi_genes <- c("Sgcd","Lgi2","Megf11", "Elavl2", "Cacna1d", "Fgf13", "Cdh4") #Not present in this section
# Unipolar brush cell - Cerebral cortex and Cochlear nucleus
CTX_CN_UBC_genes <- c("Unc5c","Tmem108","Nnat","Marchf1","Ccser1", "Sorbs2")
#Cerebral cortex neuron
CTXneuron_genes <-  c("Vamp2","Selenow","Grin2b","Snap25","Atp6v1g2","Norad", "Syp")
#Hippocamal neuron
HIPneuron_genes <- c("Ncdn","Ppfia2","Rfx3", "Ahcyl2", "Epha7")
#Cortical Interneuron
CTXInterneuron_genes <- c("Galntl6","Gad2","Nap1l5", "Grip1", "Tspyl4", "Cplx1")
#Medium Spiny neuron
CTX_TH_MSN_genes <- c("Rarb","Snhg14","Rian", "Rgs9", "Ryr3", "Gnal")
Pallium_spiny_genes <- c("Ppp1r1b")
#Cajal-Retzius cells
CTX_HIP_CRC_genes <- c("Ndnf","Reln","Ramp1", "Thsd7b", "Fat3", "Kcnb2")
#Excitary projection neurons
EP_genes <- c("Tbr1", "Neurod6", "Satb2")
#Hypothalamus
HY_genes <- c("Nkx2-1", "Sim1", "Lhx6", "Lhx8")
#Thalamus
TH_genes <- c("Tcf7l2", "Six3", "Plekhg1")
#Midbrain and Pontine neurons
MBP_genes <- c("Otx2", "Gata3", "Pax5", "Pax7", "Sox14")

# Granular cell types - Neurotransmitters
#GABAergic neurons
GABAergic_genes <- c("Slc32a1","Gabra1","Gad2","Galntl6", "Grip1", "Gbx1")
#Glutamergic neurons
Glutamate_genes <- c("Slc17a6", "Slc17a7", "Slc17a8", "Arpp21","Car10","Sv2b","Camk4", "Pcsk2", "Brinp1")
#Cholinergic neurons
Choline_genes <- c("Chat","Slc18a3","Tbx20","Chrnb3","Nppb","Ush1c", "Npy4r")
#Dopaminergic neurons
Dopa_genes <- c("Slc6a3", "Chrna6", "Gucy2c", "Aldh1a7", "Tdh")
#Serotonin neurons
Sero_genes <- c("Slc6a4","Tph2") #not in this section
#Noradrenergic neurons 
Noradren_genes <- c("Slc6a2", "Dbh") #not in this section

#Plot examples of the canonical gene expression
#Oligodendrocytes (cluster 3 and 5)
VlnPlot(object_subset, features=Oligo_genes, group.by = "seurat_cluster.projected",pt.size = 0)
#Microglial cells (cluster 21)
VlnPlot(object_subset, features=Microglial_genes, group.by = "seurat_cluster.projected",pt.size = 0)
```
**Oligodendrocyte markers expression across the spatial clusters**
![Oligo_markers](https://github.com/AThennavan/CSHL_workshops/assets/124947246/3718cabd-aa09-4a1a-a439-00495b8f3bd4)
**Microglial markers expression across the spatial clusters**
![Microglial_genes](https://github.com/AThennavan/CSHL_workshops/assets/124947246/457e30d6-cd3a-4466-bb9f-2e83dfde127e)

```{r, class.source='klippy',eval=FALSE}
#Spatially plotting oligodendrocytes (cluster 5), astrocyte (cluster 13), ependymal (cluster 22), microglial cells (cluster 21), Cortex layer GLUTamergic excitory 5 (cluster 25) and Cortex layer 6 GLUTamergic excitory (cluster 31)
Idents(object_subset) <- "seurat_cluster.projected"
cells <- CellsByIdentities(object_subset, idents = c(5, 13, 22, 21, 25, 31))
p <- SpatialDimPlot(object_subset,
cells.highlight = cells[setdiff(names(cells), "NA")],
cols.highlight = c("#FFFF00", "grey50"), facet.highlight = T, combine = T
) + NoLegend()
p
#You can also do the same plotting in the full dataset
```
**Oligodendrocytes, astrocytes, ependymal, microglial and cortex neurons plotted according to their spatial locations**
![Braincelltype_Spatiallocation](https://github.com/AThennavan/CSHL_workshops/assets/124947246/e06c15ef-07f1-411f-901e-72916ef11e9d)

### Identifying top genes for each cluster by using a single cell reference dataset

This methodology utilizes Robust Cell Type Deconvolution (RCTD) to identify cell types in the spatial dataset using a single cell dataset as reference. In this analysis, we will apply RCTD to the sketch downsampled data and then project it onto the main dataset containing all the cell types [Cable, D.M., Murray, E., Zou, L.S. et al. Robust decomposition of cell type mixtures in spatial transcriptomics. Nat Biotechnol 40, 517–526 (2022). https://doi.org/10.1038/s41587-021-00830-w)

The single cell dataset we are using as reference is a mouse scRNAseq dataset obtained from the Allen Brain Atlas (present in the data tab)
```{r, class.source='klippy',eval=FALSE}

#Read in the scRNAseq reference dataset
ref <- readRDS("~/Projects/Curiodata/allen_scRNAseq_ref.Rds")

# Create the RCTD reference object
Idents(ref) <- "subclass_label"
counts <- ref[["RNA"]]$counts
cluster <- as.factor(ref$subclass_label)
nUMI <- ref$nCount_RNA
levels(cluster) <- gsub("/", "-", levels(cluster))
cluster <- droplevels(cluster)
reference <- Reference(counts, cluster, nUMI)

# Create the RCTD reference object
reference <- Reference(counts, cluster, nUMI)
counts_hd <- object_subset[["sketch"]]$counts
cortex_cells_hd <- colnames(object_subset[["sketch"]])
coords <- GetTissueCoordinates(object_subset)[cortex_cells_hd, 1:2]
query <- SpatialRNA(coords, counts_hd, colSums(counts_hd))

#Run RCTD analysis
RCTD <- create.RCTD(query, reference, max_cores = 28)
RCTD <- run.RCTD(RCTD, doublet_mode = "doublet")

#Add the cell type annotations to the spatial dataset
object_subset <- AddMetaData(object_subset, metadata = RCTD@results$results_df)
object_subset$first_type <- as.character(object_subset$first_type)
object_subset$first_type[is.na(object_subset$first_type)] <- "Unknown"

#Visualizing cell identities in the spatial locations e.g. Layered pallium (starts with L), excitatory neurons in the cortex
Idents(object_subset) <- "first_type"
cells <- CellsByIdentities(object_subset)
excitatory_names <- sort(grep("^L.* CTX", names(cells), value = TRUE))
p <- SpatialDimPlot(object_subset, cells.highlight = cells[excitatory_names], cols.highlight = c("#FFFF00", "grey50"), facet.highlight = T, combine = T, ncol = 4)
p
```
**Excitory neurons according to Cortex Layers**
![RCTD_Mousebrainlabels](https://github.com/AThennavan/CSHL_workshops/assets/124947246/3645dc05-9e20-4792-ab35-92984c15734f)

### Identifying spatially defined tissue domains

In spatial data, we can plot biologically relevant spatial neighborhoods using the mean and the gradient of gene expression levels in a spot’s broader neighborhood. This methodology utilizes Building Aggregates with a Neighborhood Kernel and Spatial Yardstick (BANKSY) [Singhal, V., Chou, N., Lee, J. et al. BANKSY unifies cell typing and tissue domain segmentation for scalable spatial omics data analysis. Nat Genet 56, 431–441 (2024). https://doi.org/10.1038/s41588-024-01664-3]

```{r, class.source='klippy',eval=FALSE}
#Running BANKSY to produce new clusterings based on spot neighborhoods
object_subset <- RunBanksy(object_subset,
lambda = 0.8, verbose = TRUE,
assay = "sketch", slot = "data", features = "variable",
k_geom = 50
) #You can try different parameters of lambda and k_geom
object_subset <- RunPCA(object_subset, assay = "BANKSY", reduction.name = "pca.banksy", features = rownames(object_subset), npcs = 30)
object_subset <- FindNeighbors(object_subset, reduction = "pca.banksy", dims = 1:30)
object_subset <- FindClusters(object_subset, cluster.name = "banksy_cluster", resolution = 0.5) #You can try different parameters of resolution

#Plotting the BANKSY defined neighborhoods
Idents(object_subset) <- "banksy_cluster"
p <- SpatialDimPlot(object_subset, group.by = "banksy_cluster", label = T, repel = T, label.size = 4)
p

banksy_cells <- CellsByIdentities(object_subset)
p <- SpatialDimPlot(object_subset, cells.highlight = banksy_cells[setdiff(names(banksy_cells), "NA")], cols.highlight = c("#FFFF00", "grey50"), facet.highlight = T, combine = T) + NoLegend()
p
```
**Spatial Neighborhoods defined by Banksy**
![BANKSY_Spatialneighborhoods](https://github.com/AThennavan/CSHL_workshops/assets/124947246/8e13df5f-0886-4601-a6e9-f539a0fca9a1)

![Banksy_Spatialregions](https://github.com/AThennavan/CSHL_workshops/assets/124947246/a6b98151-8342-49de-a34d-d9a1b594b76a)

SpatialPCA is a spatially aware dimension reduction method that aims to infer a low dimensional representation of the gene expression data in spatial transcriptomics. SpatialPCA builds upon the probabilistic version of PCA, incorporates localization information as additional input, and uses a kernel matrix to explicitly model the spatial correlation structure across tissue locations.[Shang, L., Zhou, X. Spatially aware dimension reduction for spatial transcriptomics. Nat Commun 13, 7203 (2022). https://doi.org/10.1038/s41467-022-34879-1]

```{r, class.source='klippy',eval=FALSE}
#Converting Seurat to SpatialPCA object
Location<-as.matrix.data.frame(object_subset@images$slice1@coordinates)
Locationsubset<-Location[,1:2]
Locationsubset<-as.data.frame(Locationsubset)
Locationsubset$x<-as.numeric(Locationsubset$x)
Locationsubset$y<-as.numeric(Locationsubset$y)
Locationsubset<-as.matrix.data.frame(Locationsubset)
slideseqv2 = CreateSpatialPCAObject(counts=object_subset@assays$RNA$counts, location=Locationsubset, project = "SpatialPCA",gene.type="spatial",sparkversion="sparkx",numCores_spark=10, gene.number=3000, customGenelist=NULL,min.loctions = 20, min.features=20)

#Estimate Spatial PCs
slideseqv2 = SpatialPCA_buildKernel(slideseqv2, kerneltype="gaussian", bandwidthtype="Silverman",bandwidth.set.by.user=NULL,sparseKernel=TRUE,sparseKernel_tol=1e-20,sparseKernel_ncore=10)
slideseqv2 = SpatialPCA_EstimateLoading(slideseqv2,fast=TRUE,SpatialPCnum=20)
slideseqv2 = SpatialPCA_SpatialPCs(slideseqv2, fast=TRUE)

#Detect Spatial Domains and Visualize
clusterlabel= louvain_clustering(clusternum=14,latent_dat=slideseqv2@SpatialPCs,knearest=310)
plot_cluster(location=object_subset@location,clusterlabel,pointsize=0.5,title_in=paste0("SpatialPCA"),color_in=cbp,legend="bottom")
```
**Spatial neighborhoods defined by SpatialPCA**
![SpatialPCA_regions](https://github.com/AThennavan/CSHL_workshops/assets/124947246/1b098ec9-399c-420e-a20a-6ba61a8380ca)


###Reference - https://satijalab.org/seurat/articles/visiumhd_analysis_vignette
               https://lulushang.org/SpatialPCA_Tutorial/index.html 






