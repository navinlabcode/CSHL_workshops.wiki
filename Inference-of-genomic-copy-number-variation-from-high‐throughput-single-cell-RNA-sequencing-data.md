A major challenge for single cell RNA sequencing of human tumors is to distinguish cancer cells from non-malignant cell types, as well as the presence of multiple tumor subclones. Previous studies showed many tumor cells are aneuploid with high extend of genomic alteration. CopyKAT and InferCNV are two computational tools to identify genome-wide copy number alterations in single cells to separate tumor cells from normal cells, and tumor subclones using high-throughput sc-RNAseq data. The underlying logic for calculating DNA copy number events from RNAseq data is that gene expression levels of many adjacent genes can provide depth information to infer genomic copy number in that region. Both tools will provide a copy number heatmap and aneuploid cell predictions in their results.


## Installation
Install copykat in R studio
```r
library("devtools")
install_github("navinlabcode/copykat")
```
Install inferCNV in R studio 
pre-requisite: Install the [JAGS](https://sourceforge.net/projects/mcmc-jags/files/JAGS/4.x/) package. This can be installed for Mac, Windows, or Linux. Be sure to download and install the corresponding package matching your OS.)

```r
library("devtools")
devtools::install_github("broadinstitute/infercnv")
```
<br />
<br />



## Overview of the CopyKAT analysis workflow.

__1.stabilize variance and smooth outliers:__\
The workflow takes the gene expression matrix of unique molecular identifier (UMI) counts as input for the calculations. The analysis begins with the annotation of genes in rows to order them by their genomic coordinates. Freeman–Tukey transformation11 is performed to stabilize variance, followed by polynomial dynamic linear modeling (DLM)12 to smooth the outliers in the single-cell UMI counts (Fig. 1a).

__2.identify the confident normal cells:__\
The next step is to detect a subset of diploid cells with high confidence to infer the copy number baseline values of the normal 2N cells. To do this, we pool single cells into several small hierarchical clusters(hclust) and estimate the variance of each cluster using a Gaussian mixture model (GMM). The cluster with minimal estimated variance is defined as the ‘confident diploid cells’ by following a strict classification criterion (Fig. 1b left panel). A single cell is  defined as a confident diploid cell when the neutral distribution account for at least 99% of the expressed genes (Fig. 1b right panel).

__3.identify the breakpoints and calculate the ratio in segments:__\
To detect chromosome breakpoints, we integrate a Poisson-gamma model and Markov chain Monte Carlo (MCMC) iterations to generate posterior means per gene window(take at least 25 genes per segment) and then apply Kolmogorov–Smirnov (KS) tests to join adjacent windows that do not have significant differences in their means(merge when D< KS.cut). After identify the breakpoints across genome, the final copy number values for each segment are then calculated as the posterior averages of all genes spanning across the adjacent chromosome breakpoints in each cell (Fig. 1c).

__4.identify the aneuploid and diploid cells:__\
We then perform hierarchical clustering of the single-cell copy number data, and cutree 2 to identify the largest distance between the aneuploid tumor cells and the diploid stromal cells; The clsuter with the most overlap of pre-defined confident normal will be classified as diploid cells. however, if the genomic distance is not significant, we switch to the GMM definition model to predict single tumor cells one by one (Fig. 1d).

__5.identify subclone structure:__\
Finally, we cluster the single-cell copy number data to identify clonal subpopulations and calculate consensus profiles representing the subclonal genotypes for further analysis of their gene expression differences (Fig. 1e).

![Copykat workflow.](https://media.springernature.com/full/springer-static/image/art%3A10.1038%2Fs41587-020-00795-2/MediaObjects/41587_2020_795_Fig1_HTML.png?as=webp)

<br />
<br />
<br />
<br />


## Running copykat
### step 1: prepare the readcount input file
The only input file that you need to prepare to run copykat is the raw gene expression matrix, with gene ids in rows and cell names in columns. The gene ids can be gene symbol or ensemble id. The matrix values are often the count of unique molecular identifier (UMI) from nowadays high througput single cell RNAseq data. The early generation of scRNAseq data may be summarized as TPM values or total read counts, which should also work. 

option1.prepare from 10X output.
```r
# data was from TNBC5 in Ruli Gao et al, NBT, 2021 
data.path.to.cellranger.outs <-"/volumes/seq/projects/ARTEMIS/cellranger_v3_10/ART89PreTX_C/outs/filtered_feature_bc_matrix/"
library(Seurat)
library(readr)
library(dplyr)
raw <- Read10X(data.dir = data.path.to.cellranger.outs)
raw <- CreateSeuratObject(counts = raw, project = "copycat.test", min.cells = 0, min.features = 0)
exp.rawdata <- as.matrix(raw@assays$RNA@counts)
exp.rawdata[1:5,1:5] #rownames: gene symbol; colnames: cell id
```
option2.prepare from processed seurat obejct.
```r
raw <- read_rds('/volumes/USR1/yiyun/Project/CSHL_workshop/input/input_seu.rds')
library(Seurat)
exp.rawdata <- as.matrix(raw@assays$RNA@counts)
raw@meta.data$celltype %>% table()
normal = rownames(raw@meta.data[raw@meta.data$celltype %in% c('Fibro', 'Mye', 'T'),]) #copykat can also take normal stromal cellname as reference
```

### step 2: run copykat
Now we have prepared the input (raw UMI count matrix). we are ready to run copykat.\
__parameters:__\
<br />
__id.type = 'S'__ (input matrix gene_id is gene symbol)\
<br />
__ngene.chr = 5__ (cell filter: at least 5 genes in each chromosome to calculate DNA copy numbers, to keep more cells, we can tune this down to ngene.chr=1)\
<br />
__win.size = 25__ (gene window: 25 genes per window)\
<br />
__LOW.DR = 0.05__, __UP.DR__=0.2 (gene filter: keep genes expressed in >5%(LOW.DR) cells for data quality control. use gene expressed in >20%(UP.DR) cells for segmentation)\
<br />
__sam.name = "test"__ (your sample name)\
<br />
__distance = "euclidean"__ (distance parameters for clustering that include "euclidean" distance and correlational distance, ie. 1-"pearson" and "spearman" similarity. In general, corretional distances tend to favor noisy data, while euclidean distance tends to favor data with larger CN segments.)\
<br />
__norm.cell.names = "" __ (if you already identify the stromal cells such as fribroblast, meyloids, t cell, endothelial cells, you can output the cell anmes in the matrix to tell copykat here we have a reference data, you can use to calculate the baseline ratio. Default is "", meaning NOT input any normal reference)\
<br />
__output.seg = "FALSE"__ (output seg file which can be directly loaded to IGV viewer for visualization. Default is FALSE)\
<br />
__plot.genes = "TRUE"__ (plot of single cell copy number results, using gene by cell matrix. This is by default, plot.genes="TRUE". Gene names are labelled at the bottom of heatmap. Need to zoom in to read the tiny fonts)\
<br />
__genome = "hg20"__ (the input data genome annotation version, if it's a mouse data, use "mm10")\
<br />
__n.cores=20__ (parallel computation)\
<br />

```r
library(copykat)
#with ref
copykat.test <- copykat(rawmat=exp.rawdata, id.type="S", ngene.chr=5, win.size=25, KS.cut=0.1, LOW.DR=0.05, UP.DR=0.2, sam.name="test", distance <- "euclidean", norm.cell.names=normal, output.seg="FLASE", plot.genes="TRUE", genome="hg20",n.cores=20)

#without ref
copykat.test <- copykat(rawmat=exp.rawdata, id.type="S", ngene.chr=5, win.size=25, KS.cut=0.1, LOW.DR=0.05, UP.DR=0.2, sam.name="test", distance <- "euclidean", norm.cell.names="", output.seg="FLASE", plot.genes="TRUE", genome="hg20",n.cores=20)
```

### step 3: read copykat results

```r
setwd('/volumes/USR1/yiyun/Project/CSHL_workshop/output_copykat_noref_normal/')
library(Seurat)
library(readr)
library(dplyr)

head(pred.test)
```
    ## cell.names copykat.pred
    ## 1 Tumor_ARTC26_AAACCCACAAGTATCC    aneuploid
    ## 2 Tumor_ARTC26_AAACCCACATAGCACT    aneuploid
    ## 3 Tumor_ARTC26_AAACGAACAAAGGATT    aneuploid
    ## 4 Tumor_ARTC26_AAACGAACAAGATGTA    aneuploid
    ## 5 Tumor_ARTC26_AAACGAATCGTGTCAA    aneuploid
    ## 6 Tumor_ARTC26_AAACGCTAGAGCAAGA    aneuploid

```r
table(pred.test$copykat.pred) 
# 1989 aneuploid cells (some cells were classified as not defined because of low quality)
```
    ## aneuploid     diploid   not.defined 
    ## 1989         918         120 

```r
pred.test <- pred.test[-which(pred.test$copykat.pred=="not.defined"),] 
head(pred.test)
```
    ## cell.names copykat.pred
    ## 1 Tumor_ARTC26_AAACCCACAAGTATCC    aneuploid
    ## 2 Tumor_ARTC26_AAACCCACATAGCACT    aneuploid
    ## 3 Tumor_ARTC26_AAACGAACAAAGGATT    aneuploid
    ## 4 Tumor_ARTC26_AAACGAACAAGATGTA    aneuploid
    ## 5 Tumor_ARTC26_AAACGAATCGTGTCAA    aneuploid
    ## 6 Tumor_ARTC26_AAACGCTAGAGCAAGA    aneuploid

```r
raw <- readRDS('/volumes/USR1/yiyun/Project/CSHL_workshop/input/input_seu.rds')
raw$celltype %>% table() 
```
    ## Fibro   Mye     T Tumor 
    ## 60   592   384  1991 

```r
CNA.test <- read.table('./test_copykat_CNA_results.txt',header = T)
CNA.test[1:5,1:5]; dim(CNA.test)
```
    ## chrom chrompos  abspos Tumor_ARTC26_AAACCCACAAGTATCC Tumor_ARTC26_AAACCCACATAGCACT
    ## 1     1  1042457 1042457                    -0.1365976                     -0.097993
    ## 2     1  1265484 1265484                    -0.1365976                     -0.097993
    ## 3     1  1519859 1519859                    -0.1365976                     -0.097993
    ## 4     1  1826619 1826619                    -0.1365976                     -0.097993
    ## 5     1  2058465 2058465                    -0.1365976                     -0.097993
    ## 1] 12167  2910


### step 4: input copykat ratio matrix to copykit for further analysis
```r
source('/volumes/USR1/yiyun/Project/CSHL_workshop/Copykit_copykat_functions.R')
library(copykit, lib.loc = "/opt/R/4.1.2/lib/R/library")

cpkobj <- Copykit_copykat(CNA_result = CNA.test, genome_version = 'hg19',resolution = '200k',method = 'copykat')
assay(cpkobj, "segratio_unlog") <- 2^assay(cpkobj, "segment_ratios")
assay(cpkobj, "logr") <- assay(cpkobj, "segment_ratios")

meta <- colData(cpkobj) %>% data.frame()
  
#add copykat annotation
meta <- left_join(meta,pred.test)
colData(cpkobj)$copykat.pred = meta$copykat.pred
#add celltype annotation
cell_anno <- read.table('/volumes/USR1/yiyun/Project/CSHL_workshop/input/input_cell_annotation.txt') %>% set_colnames(c('cell.names','cell.types'))
meta <- left_join(meta,cell_anno)
colData(cpkobj)$cell.types = meta$cell.types
  
color_heat = circlize::colorRamp2(breaks = c(-0.5,0,0.5), c("dodgerblue3", "white", "firebrick3"))
pdf('heatmap_celltype.pdf',width = 10,height = 10)
print(plotHeatmap_copykatST(cpkobj,n_threads = 30, pt.name = 'test', order_cells = "hclust",
                        use_raster = T, assay = "segratio_unlog", col = color_heat,
                        row_split = 'cell.types',
                        label = c('copykat.pred','cell.types')))
dev.off()
```
<img width="784" alt="heatmap_celltype" src="https://github.com/navinlabcode/CSHL_workshops/assets/62557585/5f79c397-1ca7-45d8-885d-409cfca73aa0">

### step 5: clustering to identify subclones
```r
tumor <- cpkobj[, colData(cpkobj)$copykat.pred == 'aneuploid']
tumor <- runUmap(tumor, n_neighbors = 30, min_dist = 0)

seg_data <- t(SummarizedExperiment::assay(tumor, 'segment_ratios'))
seg_data[1:5,1:5]  
hcl <- hclust(parallelDist::parDist(as.matrix(seg_data),threads =30, method = "euclidean"), method = "ward.D2")
k <- 10
tree <- cutree(hcl,k=k)
meta <- colData(tumor)
df <- cbind(tree, meta$sample) %>% data.frame()%>% set_colnames(c(paste0('hclust_',k),'sample'))
df[,paste0('hclust_',k)] = factor(df[,paste0('hclust_',k)],levels = as.character(unique(df[,paste0('hclust_',k)])))
table(df$hclust_10)
SummarizedExperiment::colData(tumor) <- cbind(SummarizedExperiment::colData(tumor),df%>% dplyr::select(-sample))
  
pdf('heatmap_tumor_subclones.pdf',width = 10,height = 10)
print(plotHeatmap_copykatST(tumor,n_threads = 30, pt.name = 'test', order_cells = "hclust",
                              use_raster = T, assay = "segratio_unlog", col = color_heat,
                              row_split = 'hclust_10',
                              label = c('hclust_10','cell.types')))
dev.off()
```

<img width="868" alt="heatmap_tumor_subclones" src="https://github.com/navinlabcode/CSHL_workshops/assets/62557585/fa49e76d-6c2a-4160-98f7-b82ede6b409c">

### step 6: comparing the result with ground truth
copykat not captured:					
chr2q gain,	chr3p loss,	chr4 loss,	chr6 loss,	chr18 loss,	chrX gain & chrX loss

<img width="1694" alt="comparing_GT" src="https://github.com/navinlabcode/CSHL_workshops/assets/62557585/4fba1e8b-3ba5-4659-a034-509050ae2755">

<br />
<br />
<br />
<br />

## Running inferCNV
### step 1: prepare inferCNV input file
```r
raw <- read_rds('/volumes/USR1/yiyun/Project/CSHL_workshop/input/input_seu.rds')
library(Seurat)
library(readr)
library(dplyr)

#count matrix
exp.rawdata <- as.matrix(raw@assays$RNA@counts)
write.table(exp.rawdata,'/volumes/USR1/yiyun/Project/CSHL_workshop/input/input_count_matrix.txt',row.names = T,quote = F,sep = '\t')

#cell type annotation dataframe
anno <- raw@meta.data %>% select(cellname, celltype)
colnames(anno) = NULL
write.table(anno,'/volumes/USR1/yiyun/Project/CSHL_workshop/input/input_cell_annotation.txt',row.names = F,quote = F,sep = '\t')
  
gene chromosomal position annotation dataframe
full.anno <- read.delim("/volumes/USR1/yiyun/Project/CSHL_workshop/input/gencode.hg38.v28.annotation.abs.band.bed", header = TRUE, stringsAsFactors=FALSE)
gene_anno <- full.anno %>% 
    select(hgnc_symbol,chromosome_name,start_position, end_position) %>% 
    filter(hgnc_symbol %in% rownames(exp.rawdata)) %>% 
    filter(!duplicated(hgnc_symbol))
rownames(gene_anno) <- gene_anno$hgnc_symbol
gene_anno <- gene_anno %>% select(hgnc_symbol,chromosome_name,start_position,end_position)
gene_anno$chromosome_name <- paste0('chr',gene_anno$chromosome_name)
colnames(gene_anno) <- NULL
write.table(gene_anno,'/volumes/USR1/yiyun/Project/CSHL_workshop/input/input_gene_annotation.txt',row.names = F,quote = F,sep = '\t')
```

### step 2: Creating an InferCNV object based on inputs
```r
#with ref
library(infercnv)
infercnv_obj <- CreateInfercnvObject(raw_counts_matrix= './input_count_matrix.txt',
                                      annotations_file="./input_cell_annotation.txt",
                                      delim="\t",
                                      gene_order_file="./input_gene_annotation.txt",
                                      ref_group_names=c('Fibro', 'Mye', 'T'))
#without ref
infercnv_obj <- CreateInfercnvObject(raw_counts_matrix= './input_count_matrix.txt',
                                      annotations_file="./input_cell_annotation.txt",
                                      delim="\t",
                                      gene_order_file="./input_gene_annotation.txt",
                                      ref_group_names=NULL)
```   

### step3: After creating the infercnv_obj, you can then run the standard infercnv procedure via the built-in 'infercnv::run()' function
```r
infercnv_obj <- infercnv::run(infercnv_obj,
                               cutoff=0.1,  # use 1 for smart-seq, 0.1 for 10x-genomics
                               out_dir="/volumes/USR1/yiyun/Project/CSHL_workshop/output_infercnv_ref_normal/",  # dir is auto-created for storing outputs
                               cluster_by_groups=T,   # cluster
                               denoise=T,
                               num_threads = 20,
                               HMM=T)
```        

### step4: read inferCNV results
```r
library(readr)
library(dplyr)
library(inferCNV)
library(Seurat)
setwd('/volumes/USR1/yiyun/Project/CSHL_workshop/output_infercnv_ref_normal/')
infercnv_obj <- readRDS('./preliminary.infercnv_obj')
  
# 'infercnv_obj@ expr.data' : contains the processed expression matrix as it exists at the end of that stage for which that inferCNV object represents.
infercnv_obj@ expr.data[1:5,1:5]
# 'infercnv_obj@reference_grouped_cell_indices' : list containing the expression matrix column indices that correspond to each of the normal (reference) cell types.
lapply(infercnv_obj@reference_grouped_cell_indices, head)
# 'infercnv_obj@observation_grouped_cell_indices' : similar list as above, but corresponds to the tumor cell types.
lapply(infercnv_obj@observation_grouped_cell_indices, head)

#check the aneuploid cell prediction:
subclone <- read.table('/volumes/USR1/yiyun/Project/CSHL_workshop/output_infercnv_noref_normal/infercnv.observation_groupings.txt')
head(subclone)
nrow(subclone) 

#nrow(subclone) match to the number of Tumor cells previous annotated.
raw <- readRDS('/volumes/USR1/yiyun/Project/CSHL_workshop/input/input_seu.rds')
raw$celltype %>% table()

subclone$Dendrogram.Group %>% table() # the number of subclone identified by inferCNV
```  
<img width="900" alt="infercnv" src="https://github.com/navinlabcode/CSHL_workshops/assets/62557585/3b3e8014-5caf-4c22-9c82-e5364a9c6c23">

### step 5: comparing the result with ground truth
inferCNV not captured:					
chr2q gain,	chr3p loss,	chr4 loss,	chr6 loss, chr10 loss, chr11 loss, chr18 loss,	chrX gain & chrX loss
<img width="1608" alt="comparing_GT" src="https://github.com/navinlabcode/CSHL_workshops/assets/62557585/e10d36f8-98d1-4e5a-943e-21226eb6f8fb">

<br />
<br />
<br />
<br />

## Comparison between copykat and inferCNV
### running time: 
inferCNV: 3 hours (using 20 cores)\
copykat: 1 hour (using 20 cores)\

### result format:
inferCNV: normalized genes epxression matrix, ordered by chromosome position\
copykat: copy number ratios in 220k genomic bin, easily take by copykit\

### plot
inferCNV:fail to capture chr10 & chr11 loss comparing to copykat
<img width="1600" alt="copykat_inferCNV" src="https://github.com/navinlabcode/CSHL_workshops/assets/62557585/7d66c580-b1e5-4f17-afdd-e33ef76dea92">


# Session info
```r 
sessionInfo()

# R version 4.1.2 (2021-11-01)
# Platform: x86_64-pc-linux-gnu (64-bit)
# Running under: Red Hat Enterprise Linux

# Matrix products: default
# BLAS/LAPACK: /usr/lib64/libopenblasp-r0.3.3.so

# locale:
# [1] LC_CTYPE=en_US.UTF-8       LC_NUMERIC=C               LC_TIME=en_US.UTF-8        LC_COLLATE=en_US.UTF-8     LC_MONETARY=en_US.UTF-8   
# [6] LC_MESSAGES=en_US.UTF-8    LC_PAPER=en_US.UTF-8       LC_NAME=C                  LC_ADDRESS=C               LC_TELEPHONE=C            
# [11] LC_MEASUREMENT=en_US.UTF-8 LC_IDENTIFICATION=C       

# attached base packages:
# [1] stats4    stats     graphics  grDevices utils     datasets  methods   base     

# other attached packages:
# [1] infercnv_1.21.0             Matrix_1.5-3                magrittr_2.0.3              copykit_0.1.0               DNAcopy_1.68.0             
# [6] Rsubread_2.8.2              SingleCellExperiment_1.16.0 SummarizedExperiment_1.24.0 Biobase_2.54.0              GenomicRanges_1.46.1       
#[11] GenomeInfoDb_1.30.1         IRanges_2.28.0              S4Vectors_0.32.4            BiocGenerics_0.40.0         MatrixGenerics_1.6.0       
#[16] matrixStats_0.63.0          stringr_1.5.0               RColorBrewer_1.1-3          mclust_5.4.9                BiocParallel_1.28.3        
#[21] copykat_1.1.0               dplyr_1.1.3                 readr_2.1.4                 SeuratObject_4.1.3          Seurat_4.3.0               
#[26] devtools_2.4.5              usethis_2.1.6              

#loaded via a namespace (and not attached):
#  [1] scattermore_0.8        prabclus_2.3-2         coda_0.19-4            tidyr_1.3.0            ggplot2_3.4.2          knitr_1.41            
#  [7] irlba_2.3.5.1          multcomp_1.4-25        DelayedArray_0.20.0    data.table_1.14.6      RCurl_1.98-1.9         doParallel_1.0.17     
# [13] generics_0.1.3         callr_3.7.3            cowplot_1.1.1          lambda.r_1.2.4         TH.data_1.1-0          RANN_2.6.1            
# [19] future_1.29.0          tzdb_0.2.0             spatstat.data_3.0-0    httpuv_1.6.6           viridis_0.6.2          xfun_0.40             
# [25] hms_1.1.1              evaluate_0.23          promises_1.2.0.1       argparse_2.2.2         DEoptimR_1.0-10        fansi_1.0.3           
# [31] caTools_1.18.2         igraph_1.3.5           DBI_1.1.2              htmlwidgets_1.6.2      futile.logger_1.4.3    spatstat.geom_3.0-3   
# [37] purrr_1.0.1            ellipsis_0.3.2         ggnewscale_0.4.6       RcppParallel_5.1.5     libcoin_1.0-9          deldir_1.0-6          
# [43] vctrs_0.6.3            ggalluvial_0.12.3      remotes_2.4.2          ROCR_1.0-11            abind_1.4-5            cachem_1.0.6          
# [49] withr_2.5.0            robustbase_0.93-9      progressr_0.13.0       sctransform_0.3.5      treeio_1.18.1          prettyunits_1.1.1     
# [55] goftest_1.2-3          cluster_2.1.2          ape_5.8                segmented_1.4-0        lazyeval_0.2.2         crayon_1.5.2          
# [61] spatstat.explore_3.0-6 edgeR_3.36.0           pkgconfig_2.0.3        nlme_3.1-160           pkgload_1.3.4          nnet_7.3-17           
# [67] rlang_1.1.1            globals_0.16.2         diptest_0.76-0         lifecycle_1.0.3        miniUI_0.1.1.1         sandwich_3.0-2        
# [73] dbscan_1.1-10          polyclip_1.10-4        lmtest_0.9-40          aplot_0.1.2            zoo_1.8-11             ggridges_0.5.4        
# [79] GlobalOptions_0.1.2    processx_3.8.3         png_0.1-8              viridisLite_0.4.1      rjson_0.2.21           bitops_1.0-7          
# [85] KernSmooth_2.23-20     shape_1.4.6            coin_1.4-2             parallelly_1.32.1      spatstat.random_3.0-1  gridGraphics_0.5-1    
# [91] scales_1.2.1           memoise_2.0.1          plyr_1.8.8             ica_1.0-3              gplots_3.1.3           zlibbioc_1.40.0       
# [97] compiler_4.1.2         clue_0.3-60            fitdistrplus_1.1-8     cli_3.6.2              XVector_0.34.0         urlchecker_1.0.1      
#[103] listenv_0.8.0          patchwork_1.1.2        pbapply_1.6-0          ps_1.7.5               formatR_1.11           MASS_7.3-58.1         
#[109] tidyselect_1.2.0       stringi_1.7.8          forcats_0.5.1          yaml_2.3.6             locfit_1.5-9.6         ggrepel_0.9.2         
#[115] grid_4.1.2             tools_4.1.2            parallelDist_0.2.6     future.apply_1.10.0    parallel_4.1.2         circlize_0.4.14       
#[121] rstudioapi_0.13        rjags_4-14             bluster_1.4.0          foreach_1.5.2          gridExtra_2.3          Rtsne_0.16            
#[127] digest_0.6.34          shiny_1.7.3            fpc_2.2-9              Rcpp_1.0.10            later_1.3.0            RcppAnnoy_0.0.20      
#[133] httr_1.4.4             ComplexHeatmap_2.10.0  kernlab_0.9-29         colorspace_2.0-3       fs_1.5.2               tensor_1.5            
#[139] reticulate_1.28        splines_4.1.2          uwot_0.1.14            yulab.utils_0.0.4      tidytree_0.3.8         spatstat.utils_3.0-1  
#[145] sp_1.5-1               phyclust_0.1-30        ggplotify_0.1.0        flexmix_2.3-17         plotly_4.10.1          sessioninfo_1.2.2     
#[151] xtable_1.8-4           jsonlite_1.8.8         ggtree_3.2.1           futile.options_1.0.1   modeltools_0.2-23      ggfun_0.0.5           
#[157] R6_2.5.1               profvis_0.3.7          pillar_1.9.0           htmltools_0.5.6        mime_0.12              glue_1.6.2            
#[163] fastmap_1.1.0          BiocNeighbors_1.12.0   class_7.3-20           codetools_0.2-18       pkgbuild_1.3.1         mvtnorm_1.1-3         
#[169] utf8_1.2.2             lattice_0.20-45        spatstat.sparse_3.0-0  tibble_3.2.1           mixtools_1.2.0         leiden_0.4.3          
#[175] gtools_3.9.2           limma_3.50.1           survival_3.4-0         rmarkdown_2.18         munsell_0.5.0          fastcluster_1.2.3     
#[181] GetoptLong_1.0.5       GenomeInfoDbData_1.2.7 iterators_1.0.14       reshape2_1.4.4         gtable_0.3.1
``` 



