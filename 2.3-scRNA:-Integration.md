# RNA Integration Across Data Types

## Background

With ever increasing inter-institutial collaboration and larger atlas projects proper batch correction is becoming a larger problem. Samples spanning locations, laboratories, and conditions lead to complex, and nested batch effects across data.

The most common use-case is to make sure that two data sets are comparable and differences captured are not just from experimental artifacts. 


<details>
<summary > What is the difference between a batch effect and a biologically relevant difference? </summary>
Batch effects represent **unwanted** technical variation in data. These are question dependent but generally include:

* Variations in sequencing depth
* Sequencing lanes
* Read length
* Processing plates/wells
* Differences in protocols
* Differences in laboratories
* Sample handling differences
* Sample acquisition
* Sample handling
* Processing time
* Differences in reagents

While biologically relevant differences can include things like:

* Spatial differences or sampling site changes
* Interindividual variation
* Differences in sample type/treatment
* Differences in cell types or cell type proportions
* Differences in cell cycle states

</details>

However, beyond just batch correction, integration can be used for a variety of additional analyses:

>[!NOTE]
>* Batch correction.
>* Cell type labelling using an existing pre-labeled data set.
>* Combining different measured modalities (for instance, ATAC and RNA).
>* Correcting for cell state differences.

Many methods exist to this end, with differing strengths and weaknesses. And depending on the method, they output various stages of analysis including a corrected matrix (like a scaled counts matrix), or simple cell embeddings (like a umap). 

When removing batch effects from omics data, there are two major choices:
1. The method you will use.
2. The parameters (or covariates) that you will include as "batches".

>[!WARNING]
>* The thing to keep in mind is always the balance between biological variation and technical variation. The finer you go on defining batches, the most biology you might be masking. Over correcting of batch effect can mask real biological differences!

[Luecken et al. 2022](https://www.nature.com/articles/s41592-021-01336-8) provided a great benchmarking and state of the field work that is well worth reading. They tested 49 different outputs from multiple algorithms and noted that the most challenging batch effects to correct for in their benchmarking analysis on scRNA data sets were species, sampling location, and single-nucleus/single-cell RNA library preparations.

A comprehensive view on best practices is available as a part of the [single-cell best practices e-book.](https://www.sc-best-practices.org/cellular_structure/integration.html)

For a quicker read, you can check the overview provided by [10x Genomics newsletter ](https://www.10xgenomics.com/analysis-guides/introduction-batch-effect-correction).

![](https://cdn.10xgenomics.com/image/upload/v1629241143/analysis-guides/BatchCorrection-Intro.png)
_Image from [10xgenomics.com](https://www.10xgenomics.com/analysis-guides/introduction-batch-effect-correction)_

## The Goal

The peril is that we want to correct data sets without snuffing out any of the true biological signals. Today, we'll be testing out some of the integration methods listed in the Luecken et al. paper. 

We're going to integrate two scRNA datasets that use different chemistry: FLEX and 3' RNA data on the mouse forebrain and whole brain, respectively. This is supplied by 10x Genomics as example data sets.

| 3' PolyA | Flex |
| :-------------: | :-------------: |
| In the 3' PolyA capture chemistry, polyadenylated transcripts are captured and reverse transcribed into cDNA.  | In the Flex chemistry, a large library of probes with sequence specificity are annealed directly to RNA and ligated together. Completed ligated molecules are then captured and amplified.  |
| <img src="https://encrypted-tbn0.gstatic.com/images?q=tbn:ANd9GcR4-IZQKI3uXEl7CKlFoobrgd4tfO-50Kx_BQ&s" alt="3' Chemistry" width="300">  | <img src="https://gec.biotech.wisc.edu/wp-content/uploads/sites/1676/2023/01/10x-probes.jpg" alt="Flex Chemistry" height="300">   |

>[!CAUTION]
>The differences in approach and capture targets can lead to some big differences in the data. But let's see if integration could help us find the robust biological signals underlying the two strategies. 

## The Methods
Most integration methods use three general steps:
1. Dimensionality Reduction
2. Modeling and removing batch effects
3. Projection back into high-dimensional space

There are multiple ways to accomplish this second step, today we'll be using three methods which use linear embedding models (CCA, RPCA, Harmony, and FastMNN). Though there are alternative strategies that include deep learning (variational autoencoders), or global models (bulk signals).

![Overview of integration methods](https://www.sc-best-practices.org/_images/integration_overview_figure.jpeg)
_Image from [sc-best-practices.org](https://www.sc-best-practices.org)_

## The Environment

Run our singularity environment so we have all necessary libraries pre-installed.
If this is the first time, it will first automatically download it from the web. (Takes about 10 min). Otherwise, it will be cached and should open immediately.

```bash
sif="library://rmulqueen/cshl_course/scrna"

singularity shell \
--bind /volumes/USR2/Ryan/projects/cshl_workshops \
$sif 

```

## The Data

We will be using datasets from 10X Genomics to illustrate data integration across platforms.

### 10X Flex on Mouse Forebrain
[More information available here.](https://www.10xgenomics.com/datasets/10k-mouse-forebrain-ffpe-tissue-dissociated-using-gentlemacs-dissociator-singleplex-sample-1-standard)

```bash
wget https://cf.10xgenomics.com/samples/cell-exp/7.1.0/10k_mouse_forebrain_scFFPE_singleplex_Multiplex/10k_mouse_forebrain_scFFPE_singleplex_Multiplex_count_raw_feature_bc_matrix.h5
```

### 10X 3' RNA on mouse nuclei
[More information available here.](https://www.10xgenomics.com/datasets/5k-adult-mouse-brain-nuclei-isolated-with-chromium-nuclei-isolation-kit-3-1-standard)

```bash
wget https://cf.10xgenomics.com/samples/cell-exp/7.0.0/5k_mouse_brain_CNIK_3pv3/5k_mouse_brain_CNIK_3pv3_raw_feature_bc_matrix.h5
```

Because the data is going to go through similar preprocessing, we can write a function and use it twice. We'll walk through the processing again quickly, but this early section leans heavily on what you've already learned in the more general scRNA processing workshop.

First, we can download the files from the 10x website. Here we are using curl within R to download.

Arguments are [file https], [name you want to save as], [download method [curl]]

This data is compressed in h5 format, it can be [read about here.](https://www.10xgenomics.com/support/software/cell-ranger/latest/analysis/cr-outputs-h5-matrices)

```R
#R
library(Seurat) #for processing data
library(plyr) #for formatting lists
library(ggplot2) #for plotting
set.seed(1234) #set a seed so we are all consistent

system("mkdir -p plots") #this is a directory to store our output plots in
system("mkdir -p data") #this is a directory to store our raw data in

#flex dataset
download.file(
	"https://cf.10xgenomics.com/samples/cell-exp/7.1.0/10k_mouse_forebrain_scFFPE_singleplex_Multiplex/10k_mouse_forebrain_scFFPE_singleplex_Multiplex_count_raw_feature_bc_matrix.h5", 
	"data/10k_mouse_forebrain_scFFPE_singleplex_Multiplex_count_raw_feature_bc_matrix.h5",
	 method = "curl") 

#3 prime (standard) dataset
download.file(
	"https://cf.10xgenomics.com/samples/cell-exp/7.0.0/5k_mouse_brain_CNIK_3pv3/5k_mouse_brain_CNIK_3pv3_raw_feature_bc_matrix.h5", 
	"data/5k_mouse_brain_CNIK_3pv3_raw_feature_bc_matrix.h5", 
	method = "curl") 

```

## Preprocessing

This section goes line by line as a review of preprocessing data in Seurat, 
but you can skip ahead to "Wrapping it all into a function to rerun the Flex data" if you feel comfortable with processing early stages.

Now, we will define our function using the basic Seurat preprocessing that we learned previously.
You can also review an example from [Seurat's website here.](https://satijalab.org/seurat/articles/pbmc3k_tutorial)

Lets go about building up our function before we wrap it all together.
Ultimately, we want our function to look like this:

>[!NOTE]
> preprocessing_data function
> | Section | Step |
> | :--- | :---- |
> | Object Creation | <ul><li>read in data</li><li>convert to seurat object</li></ul> | 
> | Cell filtering | <ul><li>filter low quality cells</li></ul> | 
> | Linear dimensionality reduction | <ul><li>normalize data to make it more normally distributed </li><li>find informative (variable) features </li> <li>scale by the sequencing effort</li> <li>perform PCA to capture patterns of gene expression</li><li>select informative number of components from PCA</li><li>group cells in PCA space by their distances</li><li>define distance cut offs to identify clusters</li></ul>| 
> | Non-linear visualization | <ul><li>perform umap/tsne to visualize cells and clusters</li>|
> | Identify cell types by marker genes | <ul><li>use known marker genes to label celltypes</li>|
> | Return processed data | <ul><li>Done with preprocessing!</li>|

It looks like a lot, but each of these is about one line each, so the full function won't look much bigger!

### Object Creation
```R
#R
filename="5k_mouse_brain_CNIK_3pv3_raw_feature_bc_matrix.h5" #set up variable
out_prefix="3prime"

dat_matrix<-Read10X_h5(filename, use.names = TRUE, unique.features = TRUE) #read in data
#if you call this, you will see the matrix, with features on the left and cells as columns. Most spots are empty "." in sparse format.
dat_matrix[1:10,1:10] #will show you the first 10 columns and first 10 rows

dat <- CreateSeuratObject(counts = dat_matrix,assay = "RNA",project=out_prefix) #convert to seurat object
#if you call this, you will see a summary of our raw data, there are a LOT of samples (1315948) which we will now filter to just those that are proper cells
#the structure of the seurat object can be seen with this call:
str(dat)
```

### Cell filtering

You may notice that in the creation of the Seurat object the @meta.data slot included orig.ident, nCount_RNA, and nFeature_RNA, these last two are the counts of total counts [colSum(dat_matrix)] of the data matrix, and the count of unique features [colSum(dat_matrix>0)] for each cell.

Lets get a sense of what this looks like currently.

```R
summary(dat@meta.data$nFeature_RNA)
```
So most of our "cells" are actually empty! Before we filter those out ...

Let's require that cells have over 1,000 genes transcribed, but less than 10,000. This will filter out those empty GEMs and remove potential duplicates as well.
```R
dat <- subset(dat, subset = nFeature_RNA > 1000 & nFeature_RNA < 10000) #filter low quality cells
dat

#An object of class Seurat
#32285 features across 5988 samples within 1 assay
#Active assay: RNA (32285 features, 0 variable features)
# 1 layer present: counts
```
Nice! Now we're down to the expected ~5k cells! But we still have a lot of features, and most of them aren't very informative for grouping cells.

### Linear dimensionality reduction

We want to whittle down those features to those with the most variance, because those will provide the highest signal-to-noise ratio in describing our data.

```R
dat <- NormalizeData(dat, normalization.method = "LogNormalize", scale.factor = 10000) #normalize data to make it more normally distributed 

dat <- FindVariableFeatures(dat, selection.method = "vst", nfeatures = 2000) #find informative (variable) features

VariableFeatures(dat) #lets take a look at the variable features

dat <- ScaleData(dat, features = VariableFeatures(dat)) #scale by the sequencing effort
# we could also provide this scaling to all genes rather than our top 2000 features, but since we are just using the 2000 for PCA, this will save us some time

dat <- RunPCA(dat, features = VariableFeatures(object = dat))
#this outputs a list of top loaded features per PCA, both those which are positively and negatively correlated with each factor

dat <- FindNeighbors(dat, dims = 1:10) #group cells in PCA space by their distances
dat <- FindClusters(dat, resolution = 0.05) #define distance cut-offs to identify clusters
```

### Non-linear visualization

Now, we can visualize our high dimensional data on a 2D plot to get a sense of clusters and cell types.
We'll use the first 10 PCs for clustering.

```R
dat <- RunUMAP(dat, dims = 1:10) #perform umap/tsne to visualize cells and clusters
plt<-DimPlot(dat,group.by="seurat_clusters")
ggsave(plt,file=paste0("plots/",out_prefix,".umap.jpeg"))
```
Now, we have a UMAP projection of our cells!
![std umap](https://github.com/navinlabcode/CSHL_workshops/assets/11904770/1c54a8fe-88af-4503-a9cb-d93b84389f22)

### Identify cell types

There are many resources to help with cell typing, particularly for 10x Genomics' more widely used RNA kit. For mouse brain purposes we can lean heavily on:

* [The Allen Brainspan Data](https://celltypes.brain-map.org/rnaseq/mouse_ctx-hpf_10x)
* [UCSC Cell Browser](https://cells.ucsc.edu/?bp=brain~whole+brain&org=Mouse+(M.+musculus))

For our purposes, and since we are only working with few cells, lets stick to broader classifications from the Allen Brainspan data and try to keep it around 1-4 markers for broad cell types.

```R
#refine cell typing with marker genes
# Here is a named list of marker genes per cell type:
brainspan_markers=list()
brainspan_markers[["GABAergic"]]=c("Gad1","Gad2","Slc32a1") 
brainspan_markers[["Glutamatergic"]]=c("Slc17a7","Lamp5","Rorb","Fezf2") 
brainspan_markers[["Granule"]]=c("Zic1","Neurod1","Etv1")
brainspan_markers[["Astrocytes"]]=c("Aqp4","Aldh1l1","Gfap")
brainspan_markers[["OPC"]]=c("Pdgfra","Cspg4")
brainspan_markers[["Oligodendrocyte"]]=c("Opalin","Prox1","Olig1","Mbp")
brainspan_markers[["Microglia"]]=c("Fyb","C1qa","C1qc")
brainspan_markers[["Endothelial"]]=c("Cldn5") 
brainspan_markers 
features<-llply(brainspan_markers, unlist) #lets put it into a grouped format for Seurat plotting

plt<-DotPlot(dat,features, 
	dot.scale = 10,cluster.idents = TRUE) + 
	RotatedAxis()
ggsave(plt,file=paste0("plots/",out_prefix,".markers.dotplot.jpeg"),height=10,width=30,limitsize = FALSE)

plt<-FeaturePlot(dat,features=unlist(features))
ggsave(plt,file=paste0("plots/",out_prefix,".markers.featplot.jpeg"),height=30,width=30,limitsize = FALSE)

```


## Wrapping it all into a function to rerun the Flex data
Lets set up our function with two arguments.

* 'filename' is the name of the downloaded file (h5 format), just as we used to read in the h5 file
* 'out_prefix' is the character string name we want to output the files as

```R
library(Seurat) #for processing data
library(plyr) #for formatting lists
library(ggplot2) #for plotting
set.seed(1234) #set a seed so we are all consistent

#load up a common set of markers
brainspan_markers=list()
brainspan_markers[["GABAergic"]]=c("Gad1","Gad2","Slc32a1") 
brainspan_markers[["Glutamatergic"]]=c("Slc17a7","Lamp5","Rorb","Fezf2") 
brainspan_markers[["Granule"]]=c("Zic1","Neurod1","Etv1")
brainspan_markers[["Astrocytes"]]=c("Aqp4","Aldh1l1","Gfap")
brainspan_markers[["OPC"]]=c("Pdgfra","Cspg4")
brainspan_markers[["Oligodendrocyte"]]=c("Opalin","Prox1","Olig1","Mbp")
brainspan_markers[["Microglia"]]=c("Fyb","C1qa","C1qc")
brainspan_markers[["Endothelial"]]=c("Cldn5") 
features<-llply(brainspan_markers, unlist) #lets put it into a grouped format for seurat plotting

preprocessing<-function(dat,out_prefix){ 
	dat <- subset(dat, subset = nFeature_RNA > 1000 & nFeature_RNA < 10000) #filter low quality cells
	dat <- NormalizeData(dat, normalization.method = "LogNormalize", scale.factor = 10000) #normalize data to make it more normally distributed 
	dat <- FindVariableFeatures(dat, selection.method = "vst", nfeatures = 2000) #find informative (variable) features
	dat <- ScaleData(dat, features = VariableFeatures(dat)) #scale by the sequencing effort
	dat <- RunPCA(dat, features = VariableFeatures(object = dat))
	dat <- FindNeighbors(dat, dims = 1:10) #group cells in PCA space by their distances
	dat <- FindClusters(dat, resolution = 0.05)  #define distance cut offs to identify clusters
	dat <- RunUMAP(dat, dims = 1:10) #perform umap/tsne to visualize cells and clusters
		plt<-DimPlot(dat,group.by="seurat_clusters")
		ggsave(plt,file=paste0("plots/",out_prefix,".umap.jpeg"))
		
		plt<-DotPlot(dat,features, 
			dot.scale = 10,cluster.idents = TRUE) + 
			RotatedAxis()
		ggsave(plt,file=paste0("plots/",out_prefix,".markers.dotplot.jpeg"),height=10,width=30,limitsize = FALSE)

		plt<-FeaturePlot(dat,features=unlist(features))
		ggsave(plt,file=paste0("plots/",out_prefix,".markers.featplot.jpeg"),height=30,width=30,limitsize = FALSE)
	#the only new thing we need to add is to tell the function what to return, 
	#in this instance we want the full Seurat object
	saveRDS(dat,paste(out_prefix,"seuratObj.rds",sep=".")) 
	return(dat) 
}

#10x genomics standard chemistry
	filename="data/5k_mouse_brain_CNIK_3pv3_raw_feature_bc_matrix.h5"
	dat_std_matrix<-Read10X_h5(filename, use.names = TRUE, unique.features = TRUE) #read in data
	dat_std <- CreateSeuratObject(counts = dat_std_matrix,assay = "RNA",project="std") #convert to Seurat object
	std<-preprocessing(dat=dat_std,out_prefix="std") #run preprocessing

#10x genomics flex chemistry
	filename="data/10k_mouse_forebrain_scFFPE_singleplex_Multiplex_count_raw_feature_bc_matrix.h5"
	dat_flex_matrix<-Read10X_h5(filename, use.names = TRUE, unique.features = TRUE) #read in data
	dat_flex <- CreateSeuratObject(counts = dat_flex_matrix,assay = "RNA",project="flex") #convert to Seurat object
	flex<-preprocessing(dat=dat_flex,out_prefix="flex") #run preprocessing
```

And here's our UMAP projection of the flex chemistry:
![flex umap](https://github.com/navinlabcode/CSHL_workshops/assets/11904770/60dc9075-979f-4926-9e07-6a5cdd11455f)

### Assign marker-based cell typing to act as our "ground truth"

Looking at our marker plots, we can assign the rough cell typing for both std and flex objects. 
Remember that cell type identification is an iterative process. Clusters can be more coarsely or granularly defined so it is always important to go back and check through steps.
This will be useful in checking how well our different integration strategies perform.

std chemistry cell types using dotplot of marker genes:
![std markers dotplot](https://github.com/navinlabcode/CSHL_workshops/assets/11904770/d7b66701-7167-4b6d-bb6d-1e3d6059245e)

```R
library(Seurat) #for preprocessing
std<-readRDS("std.seuratObj.rds")
cluster_celltypes<-setNames(c(1,2,
	6,5,0,4,
	7,
	3,
	4),
nm=c("gabaergic_neurons","gabaergic_neurons",
	"glutamatergic_neurons","glutamatergic_neurons","glutamatergic_neurons","glutamatergic_neurons",
	"microglia",
	"oligodendrocyte",
	"astrocyte"))

match(std$seurat_clusters,cluster_celltypes)

std$celltype<-names(cluster_celltypes)[match(std$seurat_clusters,cluster_celltypes)]
saveRDS(std,"std.seuratObj.rds")
```

flex chemistry cell types using dotplot of marker genes:
![flex markers dotplot](https://github.com/navinlabcode/CSHL_workshops/assets/11904770/e0aa3194-feec-4fb5-bf14-43c25bf4254b)

```R
flex<-readRDS("flex.seuratObj.rds")
cluster_celltypes<-setNames(c(
	1,
	0,
	5,
	6,
	7,
	2,
	3,
	4),
nm=c("gabaergic_neurons",
	"glutamatergic_neurons",
	"granule",
	"microglia",
	"opc",
	"oligodendrocyte",
	"astrocytes",
	"endothelial"))
match(flex$seurat_clusters,cluster_celltypes)

flex$celltype<-names(cluster_celltypes)[match(flex$seurat_clusters,cluster_celltypes)]
saveRDS(flex,"flex.seuratObj.rds")


```

# Now lets get to integrating!
We can process the data with the same preprocessing function as above as long as we maintain the same R session. (If not just copy and paste the function and the features list into the new session.)

Running the initial preprocessing will show the problem that we face, the data, despite having the same cell types, does not overlap due to the technical differences.

## Plotting the merged data (prior to integration)
```R
library(Seurat) #for preprocessing
library(ggplot2) #for plotting

flex<-readRDS("flex.seuratObj.rds")
out_prefix="unintegrated"
merged_dat<-merge(std, y = flex, add.cell.ids = c("3prime", "flex"))
merged_dat<-preprocessing(dat=merged_dat,out_prefix="unintegrated") #run preprocessing
plt_unintegrated<-DimPlot(merged_dat,group.by=c("celltype","orig.ident"))
ggsave(plt_unintegrated,file=paste0("plots/",out_prefix,".umap.jpeg"),width=10)

```
![unintegrated umap](https://github.com/navinlabcode/CSHL_workshops/assets/11904770/4bd64ad4-4bf3-465e-a18c-5f148ce3e343)

>[!CAUTION]
>Gross, dude. Those chemistries don't overlap at all, even though the samples and cell types are similar!


I know I already mentioned it, but it bears repeating; there are many integration methods available, each with their own strengths. 
The study by Luecken et al. is a really great comprehensive view of the field of integration for both RNA and ATAC data. 
https://www.nature.com/articles/s41592-021-01336-8

Because we are using merge to combine our data, we are split across layers by method (3prime/flex) in the Seurat object. 

>[!NOTE]
>This is a feature of Seurat v5, for earlier versions, you have to specify the metadata column that contains your batch information.

We can than use Seurat's IntegrateLayers function with a couple of different methods to test how well the integration works. The independently labelled cell types will be our gold standard to see how they do.



```R
library(Seurat) #for preprocessing
library(ggplot2) #for plotting
library(SeuratWrappers)
library(patchwork)
merged_dat<-readRDS("unintegrated.seuratObj.rds")
#increase the global memory limit for this session
options(future.globals.maxSize = 5.0 * 1e9)

#our data is split into layers 
merged_dat <- IntegrateLayers(
  object = merged_dat, method = CCAIntegration,
  orig = "pca", new.reduction = "integrated.cca",verbose=FALSE)

merged_dat <- IntegrateLayers(
  object = merged_dat, method = RPCAIntegration,
  orig = "pca", new.reduction = "integrated.rpca",verbose=FALSE)

merged_dat <- IntegrateLayers(
  object = merged_dat, method = HarmonyIntegration, npcs=10,
  new.reduction = "integrated.harmony",verbose=FALSE,
  max.iter.harmony=30)

merged_dat <- IntegrateLayers(
  object = merged_dat, method = FastMNNIntegration,
  orig.reduction = "pca", new.reduction = "integrated.mnn",verbose=FALSE)

plot_integrations<-function(integration_method){
	merged_dat <- RunUMAP(merged_dat, dims = 1:10, 
		reduction = integration_method,
		reduction.name=paste0(integration_method,"_umap"))
	plt <- DimPlot(merged_dat, group.by = c("celltype",'orig.ident'),reduction=paste0(integration_method,"_umap"),alpha=0.5)+ggtitle(paste0(integration_method,c("_clusters","_tech")))
	return(plt)
}

plt_list<-lapply(c("integrated.cca","integrated.rpca","integrated.harmony","integrated.mnn"), plot_integrations)
#also generate plot of unintegrated for comparison
unintegrated_plot<-DimPlot(merged_dat, group.by = c("celltype",'orig.ident'),reduction="umap",alpha=0.5)+ggtitle(paste0("unintegrated",c("_clusters","_tech")))

full_list<-c(list(unintegrated_plot),plt_list)

ggsave(wrap_plots(full_list,ncol=1),file=paste0("plots/integrations.umap.jpeg"),width=10,height=25,limitsize = FALSE)

```
Lets see how they did with the default settings!

![integrations umap](https://github.com/navinlabcode/CSHL_workshops/assets/11904770/64cc41bf-df97-43ae-a071-3dbc30a9d036)

>[!NOTE]
> Observe how some integration methods perform better than others. Remember - we want a balance of conserving the biological information, while decreasing the technical artifacts. Not all clusters are expected to fully integrate, since one data set is from the cortex while the other is from the whole brain.

I think the CCA method looks decent. Lets proceed with that one. 

>[!NOTE]
>*For brevity we are eye-balling methods based on our cell type annotations, however we can quantify this as well. Some methods that have been proposed for measuring the success of integration correcting for batch effects and limiting loss of biological information include k-nearest-neighbor batch effect tests (kBET), and the average silhouette width (ASW).

## Cell Type Label Transfer

Another benefit of data integration is the ability to cell type unknown cells in a more holistic method than just a dozen marker genes.

Lets see how it performs by wiping our labels off the FLEX data set and using our integration to relabel them.

```R
std<-readRDS("std.seuratObj.rds")
flex<-readRDS("flex.seuratObj.rds")

flex$celltype_markerbased<-flex$celltype #back up our marker based method

#build up our anchors across data sets
anchors <- FindTransferAnchors(reference = std, query = flex, 
	dims = 1:10, reference.reduction = "pca")
flex_predictions <- TransferData(anchorset = anchors, refdata = std$celltype, dims = 1:10)
flex <- AddMetaData(flex, metadata = flex_predictions)

plt <- DimPlot(flex, group.by = c("celltype_markerbased",'predicted.id'),alpha=0.5)+ggtitle(c("Marker-Based","Anchor-Predictions"))
ggsave(plt,file=paste0("plots/flex_celltype_predictions.umap.jpeg"),width=10)
```

![flex_celltype_predictions umap](https://github.com/navinlabcode/CSHL_workshops/assets/11904770/4ed75e45-05ea-430c-b27f-ae58210d8ca6)

Take a moment to study these embeddings, which cell types worked well, which did not? Does this make sense given our data?

>[!NOTE]
>* Theres plenty more to consider in optimizing these integration methods, despite our data sets being fairly simple comparisons. 
>* This exercise is left for the reader, but try these same integration methods with numbers of variable gene counts, scaled vs. unscaled data, and differing numbers of integrated dimensions.

Thanks for joining in this data integration workshop! I hope this provided a good introduction to introduction, theres plenty more to explore with your own data to optimize your science!

