# Introduction to Seurat

This is an R Markdown document that was designed to review Seurat and 
basic analysis of single cell RNA-seq (scRNA) data. 
 
For this tutorial we will be using a mouse brain samples from 10X
snRNA(<https://www.10xgenomics.com/datasets/5k-adult-mouse-brain-nuclei-isolated-with-chromium-nuclei-isolation-kit-3-1-standard>)
and Flex
(<https://www.10xgenomics.com/datasets/10k-mouse-forebrain-ffpe-tissue-dissociated-using-gentlemacs-dissociator-singleplex-sample-1-standard>).

This tutorial will review the following items in standard analysis of
using the Seurat package: 

1. Create Seurat objects \* single sample \* a
list of samples

1.  Examine basic quality control
    -   number of genes (nFeature_RNA)
    -   number of UMIs (nCount_RNA)
    -   number of cells
    -   percentage of mito/ribo genes
2.  Normalization of data
    -   sctransform - normalization and variance stabilization of
        molecular count data or can be adjusted by molecular items such
        as percent.mt
        -   This replaces a number of normalization procedures and
            usually takes more time but is prefer
        -   based on this method:
            <https://genomebiology.biomedcentral.com/articles/10.1186/s13059-021-02451-7>
        -   Seurat - manuscript covering sctransform
            <https://link.springer.com/article/10.1186/s13059-021-02584-9>
    -   Previous version would use NormalizeData - global-scaling
        normalization method “LogNormalize” as well as scaling methods
        “ScaleData” and the “FindVariableFeatures” as well. These are
        all normalization steps to help compare data between samples and
        to allow parametric methods to be used by shifting the data into
        a normal distribution as apposed the skewed distribution which
        requires non-parametric tests.
3.  Cluster the cells
    -   reduce dims and project onto 2D spaces
    -   find clusters with different resolution (low and high)
    -   how to you choose a resolution?
4.  Finding differential expressed features
    -   differential gene expression between clusters
    -   cluster naming
5.  Assigning cell type identity to clusters
    -   manual assignment based on top genes
    -   non-manual assignment based on label transfer from using
        libraries like SingleR

## Additional Resources

Coursea courses you might consider for `R` coding training although not
for specific single cell analysis. 

1. Applied Data Science with R Specialization - focus more on applied coding.

2. Data Science: Foundations using R Specialization - more based on fundamentals and concepts.

General Written Resources

-   <https://learn.gencore.bio.nyu.edu/single-cell-rnaseq/> (slightly
    out of date but still provides a good overview)

Youtube tutorials 

1. for basic R understanding and tutorials consider these: \* <https://michaelgastner.com/R_for_QR/index.html> 

2. for more bioinformatics specific analysis consider these youtube items if you don’t want to look for a courea course.

-   <https://www.youtube.com/c/ChipsterTutorials/featured>
-   <https://www.youtube.com/c/Bioinformagician>

## R project

For this tutorial, we used R 4.4.1 for MacOS: R-4.4.1-arm64.pkg
(<https://cloud.r-project.org/bin/macosx/>)

### Helpful R tips

-   If you want to know more about a function there is a function you
    can use `?FUNCTION_NAME` to examine the inputs, where
    `FUNCTION_NAME` is the name of the function using the correct
    function capitalization.

-   If you doing this in an interactive version you can use the files
    location and walk the click through to get the data location and set
    a new direction - using R studio use the side panel with the Files
    and you can walk through your home directory and set a new
    directory.

## R Libraries

We will be using the following libraries. 
These should be available if you are using the server. However, you might need to install them.

Note, this tutorial was prepared using `R version 4.4.1 (2024-06-14)` and
Seurat 5, but should work fine with version 4.

Most of R packages can install XXX pacakge using:
`install.packages('XXX')`, alternative ways `BiocManager::install('XXX')` or `remotes::install_github('XXX')`

Install multiple packages using: `install.packages(c("P1","P2","P3",dependencies = TRUE)` 

Install packages with specific version using: `remotes::install_version('XXX',version=1.2-3)`

``` r
{
package_list <- c("knitr","flexdashboard","tidyverse","ggplot2","patchwork","Seurat","remotes")
install.packages(package_list,dependencies = TRUE)

remotes::install_github('satijalab/seurat-wrappers')

package_list_BM <- c("SingleR","gypsum","scRNAseq","scater","scran")
BiocManager::install(package_list_BM)
}
```

``` r
## load packages
{
library(knitr)
library(flexdashboard)

knitr::opts_chunk$set(
  cache = TRUE,
  cache.lazy = FALSE,
  tidy = TRUE,
  autodep=TRUE)

suppressPackageStartupMessages({
  
## basic
library(dplyr)
library(ggplot2)
library(patchwork)
library(plyr)
  
## Seurat
library(Seurat)
library(SeuratObject,)
library(SeuratWrappers)
  
## cell annotation  
library(SingleR)  
library(scRNAseq) 
library(scater)

})

}
```

## Set working direcotry

This will need to be changed to the specific location where you have placed the data. You should specific where you are working and set the directory.

**Functions for this section:**

1.  `<-` Base R function - this is the assign function that is fairly R
    specific. You can also use `=` which is a more common assign syntax
    in other languages.

2.  `setwd` Base R function - This will set your directory to the string
    you provided. If you have permissions to that location and if you
    have provided a validate option.

**Note** the slash direction is due to being run on either a Mac or
Linux, If you are using a Windows machine you your slashes will be `\`
instead this can be set using the `.` if are unsure.

**Note** Ideally, you would not need to set your working directory your
files should be together in a folder with in general, I suggest a
strucTRUE of functions, reports, and data under each project folder.

``` r
your_working_dir <- "/Volumes/USR3/ctang4/CSHL/RMD"
setwd(your_working_dir)
```

## Data Downlaods

Before staring this tutorial, please making sure you the data was
downloads to your working path. In most cases, the easy way is to
downloaded the cell matrix files (usually in HDF5 format for R or H5AD
format for python).

``` r
## download the snRNA HDF5 file for 5K adult mouse brain
system("wget https://cf.10xgenomics.com/samples/cell-exp/7.0.0/5k_mouse_brain_CNIK_3pv3/5k_mouse_brain_CNIK_3pv3_filtered_feature_bc_matrix.h5")

## download the Flex HDF5 file for 10k Mouse Forebrain FFPE Tissue
system("wget https://cf.10xgenomics.com/samples/cell-exp/7.1.0/10k_mouse_forebrain_scFFPE_singleplex_Multiplex/10k_mouse_forebrain_scFFPE_singleplex_Multiplex_count_raw_feature_bc_matrix.h5")
```

Alternative, the fastq files can be retrieved and self-process with 10X
cell-ranger, which usually require large compute resource (typically,
server required).
(<https://www.10xgenomics.com/support/software/cell-ranger/latest>).
Both cell-ranger and corresponding reference needs downloads and
install.

``` r
## get the Fastq files
system("wget https://cf.10xgenomics.com/samples/cell-exp/7.0.0/5k_mouse_brain_CNIK_3pv3/5k_mouse_brain_CNIK_3pv3_fastqs.tar")
## unzip them is necessary
system("tar -xzvf 5k_mouse_brain_CNIK_3pv3_fastqs.tar")

## run cellranger count
system("/path/to/your/cellranger count --id=mousebrain5k --reference=/path/to/your/reference/refdata-gex-GRCm39-2024-A/ --fastqs=/path/to/your/fastq/5k_mouse_brain_CNIK_3pv3_fastqs --sample=mousebrain5k")
```

## Create Seurat Objects from h5

You can read in data from `Read10X_h5 (h5) / read_h5ad (h5ad)` format or
from more basic output of `Read10X` which takes the input of a directory
with three files `matrix.mtx` file, `barcodes.tsv` file, and `genes.tsv`
file.

**Note** h5 is used because you can provide just one file with the same
information in a sparse matrix format. This is the format these files
were uploaded as into GEO which makes them the easiest to get in the
case of this project.

### Reading in object

Functions for this section:

1.  `list.files` base R function - lists the file in a vector

2.  `paste0` base R function - concatenated together strings default is
    directly connected aka 0 spaces.

3.  `print` base R function - prints output to screen

4.  `Read10X_h5` **seurat** - reads in a h5 matrix and transforms it to
    a sparse matrix.

``` r
## snRNA HDF5 file for 5K adult mouse brain
data_Raw <- Read10X_h5("../Database/RNA10X/5k_mouse_brain_CNIK_3pv3_filtered_feature_bc_matrix.h5")

## Flex HDF5 file for 10k Mouse Forebrain FFPE Tissue data_Raw <-
## Read10X_h5('/volumes/USR3/ctang4/CSHL/Database/Flex10X/10k_mouse_forebrain_scFFPE_singleplex_Multiplex_count_raw_feature_bc_matrix.h5')

## each row is a gene, each column is a cell
data_Raw[1:10, 1:10]
```

    ## 10 x 10 sparse Matrix of class "dgCMatrix"

    ##   [[ suppressing 10 column names 'AAACCCAAGGCATCAG-1', 'AAACCCAAGGTTCACT-1', 'AAACCCACAAAGGCTG-1' ... ]]

    ##                              
    ## Xkr4    3 3 9 12 19 8 2 1 . 5
    ## Gm1992  . . 1  .  . . . . . .
    ## Gm19938 . . 3  1  . . . . . 1
    ## Gm37381 . . .  .  . . . . . .
    ## Rp1     . . .  .  . . . . . .
    ## Sox17   . . .  .  . . . . . .
    ## Gm37587 . . .  .  . . . . . .
    ## Gm37323 . . .  .  . . . . . .
    ## Mrpl15  . . .  .  . . . . . .
    ## Lypla1  . . .  3  1 . . . . .

``` r
dim(data_Raw)
```

    ## [1] 32285  7377

### Initialize object

I usually suggest to be consistent with how you are assigning features
but here I just wanted to show that the `=` and \`\`\`\<-\`\`\`\` both
work to assign items.

**Note** We call these features not genes because we use a very similar
form for other items. Such as when you have antibodies or other
information also held in these locations.

Here we choose how much of the raw data we want to work with by setting
specific limits.

Here we state that we require a gene to be present in at least
`min_cells` cells and each cell is required to have at least
`min_features` features or genes.

Functions:

`CreateSeuratObject` **SeuratObject function - this creates a Seurat
object from the raw data, we also can project, the min cells and min
features/genes.** For a completely raw results you would not set both of
those to zero.

**Note** The min cells and min features are unique but a good starting
place. This set and determine experimentally or if you have preexisting
information about the data. For example an immune set we would lower the
threshold, for frozen or nuclei samples we would also set a lower
threshold.

-   For `min.cells` a good starting place for a min between 3-5 cells.
    However, sometimes it makes sense to not include this threshold at
    all for a single sample and only apply it when you have multiple
    samples.

-   For `min.features` (fresh single cell) a good starting place for
    fresh samples is between 100 to 200. Lean towards lower bound for
    immune heavy samples where you have selected for immune cells in
    your experiment. If you have very viable and therefore very good
    samples having this set at higher end makes sense. This number is
    also going to be impacted by sequencing coverage and depth. I would
    usually start at 200 for these.

-   For `min.features` (frozen or single nuclei) a good starting place
    for frozen or nuclei samples reasonable range is between 50 to 150.
    Lean towards lower bound for immune heavy samples where you have
    selected for immune cells in your experiment. I would usually start
    at 100 for these.

-   **Alternative method of thresholding** Other people also will choose
    their ranges using the standard dev or median absolute deviation.
    However you need to be careful with these and usually these do not
    help for setting the lower bound of the threshold so much as the
    upper.

``` r
## create SeuratObject
Data_Raw <- CreateSeuratObject(counts = data_Raw, min.cells = 0, min.features = 0)  ## we load a processed matrix, so without further filter
Data_Raw
```

    ## An object of class Seurat 
    ## 32285 features across 7377 samples within 1 assay 
    ## Active assay: RNA (32285 features, 0 variable features)
    ##  1 layer present: counts

``` r
## Downsample to 5,000 cells for demonstrate purpose (optional) Data_Raw <-
## Data_Raw[,sample(colnames(Data_Raw),size = 5000, replace = F)] Data_Raw
```

## Basic quality control

Below we add the percentage of a specific feature In this object we are
assigning the seurat object a meta feature called `percent.mt` for
percent of mitochondrial genes.

Functions: 1. `PercentageFeatureSet` - Seurat specific function which
use regular expression patterns that for your features to or specific
match to calculate the percentage of that type of gene makes up cell
gene expression from your observed items.

For R regular expressions a good source is -
<https://r4ds.had.co.nz/strings.html> or
<https://www.datacamp.com/tutorial/regex-r-regular-expressions-guide>.

1.  `^` at the beginning of the regular expression this notes that this
    should be the first character.

2.  `RP[SL]` In this expression, “RP” matches genes that encode for
    ribosomal proteins, “S” or “L” specifies the subunit of the ribosome

3.  `:digit:` matches any digit

4.  `|` this an or functions

### Mitochondrial genes percentage

Here is the example with mitochondrial genes percentage, which is often
used to assess sample quality with a high fraction of apoptotic or
lysing cells. High in this case is consider bad.

``` r
Data_Raw[["percent.mt"]] <- PercentageFeatureSet(Data_Raw, pattern = "^MT-")
```

### Ribosomal genes percentage

Ribosomal protein genes are used in the filtering of single-cell RNA
sequencing data to assess the quality of the data and remove
poor-quality cells. The proportion of ribosomal protein reads can be an
indicator of RNA degradation, and high ribosomal protein content can be
associated with specific cell types, such as immune cells.

However, the demonstration data we used have already filtered out all
the Ribosomal and Mitochondrial Genes.

``` r
Data_Raw[["percent.rb"]] <- PercentageFeatureSet(Data_Raw, pattern = "^RP[SL][[:digit:]]|^RPLP[[:digit:]]|^RPSA")
```

### ratio of genes and umi

This produces a ratio that related to how much saturation of the umis
there per gene.

``` r
Data_Raw[["umi_gene_ratio"]] <- log10(Data_Raw@meta.data$nCount_RNA/Data_Raw@meta.data$nFeature_RNA)
```

### Mitochondrial and Ribosomal genes percentage

Add the Mitochondrial and Ribosomal genes percentage together.

``` r
Data_Raw[["mt_rb"]] <- Data_Raw@meta.data$percent.mt + Data_Raw@meta.data$percent.rb
```

### Example the structure

Examine the meta data where QC or cells specific information could be
stored.

Functions:

1.  `head` function from utils package (fairly basic R package). This
    results the first part of a data frame, table, matrix or vector.

2.  `tail` function that starts from the bottom instead of the top.

This specifically examine the meta data in the Seurat object and looks
at top 5 items.

If you wanted to look at the whole thing you can use `view` but it can
crash R if too large.

``` r
head(Data_Raw@meta.data, 5)
```

    ##                       orig.ident nCount_RNA nFeature_RNA percent.mt percent.rb
    ## AAACCCAAGGCATCAG-1 SeuratProject       2124         1199          0          0
    ## AAACCCAAGGTTCACT-1 SeuratProject       6981         3088          0          0
    ## AAACCCACAAAGGCTG-1 SeuratProject       9361         3545          0          0
    ## AAACCCACAATGACCT-1 SeuratProject      13741         4284          0          0
    ## AAACCCACACGAGGAT-1 SeuratProject      16633         4994          0          0
    ##                    umi_gene_ratio mt_rb
    ## AAACCCAAGGCATCAG-1      0.2483353     0
    ## AAACCCAAGGTTCACT-1      0.3542403     0
    ## AAACCCACAAAGGCTG-1      0.4217060     0
    ## AAACCCACAATGACCT-1      0.5061689     0
    ## AAACCCACACGAGGAT-1      0.5225220     0

It is also going to check the summary for the items before you move on.
All the Ribosomal and Mitochondrial gene percent are zero due to they
are single nucleus RNA sequence.

``` r
summary(Data_Raw@meta.data)
```

    ##          orig.ident     nCount_RNA     nFeature_RNA    percent.mt   percent.rb
    ##  SeuratProject:7377   Min.   :  500   Min.   : 215   Min.   :0    Min.   :0   
    ##                       1st Qu.: 1917   1st Qu.:1127   1st Qu.:0    1st Qu.:0   
    ##                       Median : 4319   Median :2168   Median :0    Median :0   
    ##                       Mean   : 5296   Mean   :2212   Mean   :0    Mean   :0   
    ##                       3rd Qu.: 7187   3rd Qu.:3050   3rd Qu.:0    3rd Qu.:0   
    ##                       Max.   :49015   Max.   :7579   Max.   :0    Max.   :0   
    ##  umi_gene_ratio        mt_rb  
    ##  Min.   :0.06508   Min.   :0  
    ##  1st Qu.:0.21110   1st Qu.:0  
    ##  Median :0.30444   Median :0  
    ##  Mean   :0.30795   Mean   :0  
    ##  3rd Qu.:0.38771   3rd Qu.:0  
    ##  Max.   :0.89587   Max.   :0

### Visualize the QC

One of the first items you want to do when looking at your data is
visualize the quality of the samples.

#### Violin Plots

Visualize QC metrics as a violin plot.

Functions:

1.  `VlnPlot` - Seurat specific function which can show violin plot of
    single cell data this can be anything from QC metrics, meta data,
    scores or single or combined gene expression values. Note you can
    have multiple items including different ncols.

When you examining the violin plots, some cut offs to keep in mind are
either using the standard deviations or median absolute deviations.
Alternatively strict pre-defined cuts offs are possible. However, these
are often very arbitrary and likely need to vary by sample.

As discussed previously:

-   **nfeature**: represents the number of unique genes detected in each
    cell

-   **nCount**: represents the total number of molecules (UMIs) detected
    within a cell

-   **umi gene ratio**: represents the number of genes detected per UMI
    (unique molecular identifier) for each cell. A higher UMI gene ratio
    indicates that more genes are detected per UMI, which is generally
    considered a good indicator of data quality. However, can also show
    duplicates.

-   **percent mt**: percent of mitochondrial genes.

-   **percent rb**: percent of Ribosomal genes.

-   **mt rb**: percent of mitochondrial genes and Ribosomal genes
    together.

``` r
# VlnPlot(Data_Raw, features = c('nFeature_RNA', 'nCount_RNA',
# 'umi_gene_ratio', 'percent.mt', 'percent.rb', 'mt_rb'), ncol = 3)
VlnPlot(Data_Raw, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3)
```

![vis_qc_vln-1](https://github.com/navinlabcode/CSHL_workshops/assets/137085081/a497d7a6-4093-4001-b253-3d9cb43a4973)

#### Scatter Plots

Visualize QC metrics as a scatter plot to visualize feature-feature
relationships.

Example:

-   nCounts vs nfeatures (Where an identity line is almost expected)

-   nCounts vs mito genes (where the relation is less focused)

Functions: 1. `FeatureScatter` - Seurat function to create a scatter
plot using 2 different features. Here you can examine how these items or
correlated or not. Note this by default using **Pearson correlation**
between the 2 features. In the most basic form you specific the 2
different features.

``` r
plot1 <- FeatureScatter(Data_Raw, feature1 = "nCount_RNA", feature2 = "nFeature_RNA")
plot2 <- FeatureScatter(Data_Raw, feature1 = "nCount_RNA", feature2 = "percent.mt")
plot1 + plot2
```
![vis_qc_scat1-1](https://github.com/navinlabcode/CSHL_workshops/assets/137085081/f52db9d8-761a-4b39-8944-4c3259db5ccc)

-   nCounts vs ribo genes (where the relation is less focused)

-   mito genes vs ribo genes

``` r
plot3 <- FeatureScatter(Data_Raw, feature1 = "nCount_RNA", feature2 = "percent.rb")
plot4 <- FeatureScatter(Data_Raw, feature1 = "percent.mt", feature2 = "percent.rb")
plot3 + plot4
```
![vis_qc_scat2-1](https://github.com/navinlabcode/CSHL_workshops/assets/137085081/038d9282-4613-4d2f-8c79-10be7f519671)

## QC

Filtering criterion： 
1) genes detected in \< 3 cells were excluded 
2) cells with \< 100 total detected genes were excluded 
3) (skip for now)cells with \>= 20% of mitochondria-expressed genes were excluded High content of mitochondrial RNA may indicate apoptosis.

``` r
Data <- CreateSeuratObject(data_Raw, min.cells = 3, min.features = 100, project = "snRNA")
# Data[['percent.mt']] <- PercentageFeatureSet(object = Data, pattern = '^MT-')
# Data <- subset(x = Data, subset =percent.mt < 20)

## addition way to filter low quality cells Data <- subset(Data, subset =
## nFeature_RNA > 1000 & nFeature_RNA < 10000) #filter low quality cells

QC_ratio <- round(ncol(Data)/ncol(Data_Raw) * 100, 2)

flexdashboard::gauge(QC_ratio, min = 0, max = 100, symbol = "%", gaugeSectors(success = c(50, 100),
    danger = c(0, 50)))
```
<img width="263" alt="image" src="https://github.com/navinlabcode/CSHL_workshops/assets/137085081/2c954413-9144-4e19-a21d-7ca92cd2dd9e">

## Data Normalization

### sctransform

We diverge a little from the paper here due to using the SCTranform on
mito but it possible to do this on other features which you feel are
changing or most effecting the outcome. This is one of the slower
functions and one I usually suggest that you use on a cluster not on
individuals laptops. However, most standard laptops and desktops can
handle 1 to 5 samples for SCTransform or around 5k to 50K cells. When
you go beyond 50K cells I suggest you start looking into a cluster, or
verify that you computer can handle it. Note, if you do not have
multiple processors you will run into issues or the analysis will be
very slow.

Seurat provide a fairly good walk through -
<https://satijalab.org/seurat/articles/sctransform_vignette>

It also works to replace the following three commands which were used in
the paper: specifically `NormalizeData()`, `ScaleData()`, and
`FindVariableFeatures()`.

Function: 1. `SCTransform` - There is a whole vignette and papers
specifically on what this does. However, what should keep in mind is
this (normalizes, scales, regresses out specific variables usually items
which are thought to relate to quality). In this case we will be using
percentage mito to regress out.

Specifically this is used to “correct” the counts. To make them easier
to use you use log1p(counts) - changes the data shape to be more of
normal distribution.

The scale.data so that more center by calculate pearson residuals. This
also include the sctransform and variance stabilization to which is
saved in a slot of new assay.

This can be slow and often people do not look at all feature, but can
change the “variable.features.n” to have more items but currently it
only examines the top features.

``` r
# data <- SCTransform(data, vars.to.regress = 'percent.mt', do.scale = TRUE,
# verbose = FALSE)
Data <- SCTransform(Data, do.scale = TRUE, verbose = FALSE)

DefaultAssay(Data)  ## the default assay will automatic switch from 'RNA' to 'SCT'
```

    ## [1] "SCT"

### Variable genes

Here we examine the identified most highly variable genes.

These genes might provide information about the sample or clusters or if
you are looking at multiple different items might show you batch effects
or effects between groups. House keeping genes would not be expected to
be in this, but cell type or treatment specific genes might show up
here.

``` r
top10F <- head(VariableFeatures(Data), 10)
head(VariableFeatures(Data), 10)
```

    ##  [1] "Gpc5"     "Adarb2"   "Hbb-bs"   "Hba-a1"   "Hba-a2"   "Hbb-bt"  
    ##  [7] "Erbb4"    "Nxph1"    "Il1rapl2" "St18"

Here we plot the genes to examine the different features with labels.

Function:

1.  `VariableFeaturePlot` this highlight all the variable features. this
    is a dot plot that shows residual variance and the generic mean.

``` r
# plot variable features with and without labels
var_plot <- VariableFeaturePlot(Data)
labtop10_plot <- LabelPoints(plot = var_plot, points = top10F, repel = TRUE)
```

    ## When using repel, set xnudge and ynudge to 0 for optimal results

``` r
labtop10_plot
```
![labtop10_plot-1](https://github.com/navinlabcode/CSHL_workshops/assets/137085081/c74b8bb2-99e7-4d9c-bdeb-1884034d541d)

## Linear dimensional reduction

Here we start to run different linear reduction. One of the the most
standard methods of dimensional reduction is PCA.

Function:

1.  `RunPCA` This run the PCA for dimension reduction.

``` r
Data <- RunPCA(Data, features = VariableFeatures(object = Data))
```

    ## PC_ 1 
    ## Positive:  Dlg2, Fgf14, Celf2, Csmd1, Syt1, Lrrc7, Dlgap2, Meg3, Rbfox1, Erc2 
    ##     Nrg1, Nrxn3, Snhg11, Nrg3, Nlgn1, Kalrn, Lrfn5, Kcnq5, Il1rapl1, Grm5 
    ##     Fgf12, Grin2a, Kcnip4, Negr1, Plcb1, Sgcz, Anks1b, Rims1, Kcnd2, Pde10a 
    ## Negative:  Fth1, mt-Co1, Apoe, mt-Co3, mt-Co2, mt-Nd4, mt-Atp6, Cst3, Gm42418, Rplp1 
    ##     mt-Nd2, mt-Cytb, mt-Nd1, Rps21, Cox8a, Rps29, Calm1, Rpl13, Cox4i1, mt-Nd5 
    ##     Rps24, Rpsa, Eef1a1, Rpl9, mt-Nd3, Rpl41, Rpl37, Rps14, Rps23, Fau 
    ## PC_ 2 
    ## Positive:  Magi2, Pcdh9, St18, Pde4b, Prr5l, Tmeff2, Qk, Plcl1, Fnbp1, Plp1 
    ##     Edil3, Rnf220, Neat1, Phlpp1, Nkain2, Slc24a2, Frmd5, Zeb2, Dock10, St6galnac3 
    ##     Mast4, Mog, Arhgap23, Aspa, Enpp2, Mag, Ano4, Mbp, Mapt, Fgfr2 
    ## Negative:  mt-Atp6, mt-Cytb, mt-Co2, mt-Co1, mt-Co3, mt-Nd4, mt-Nd2, mt-Nd1, mt-Nd3, mt-Nd5 
    ##     Camk2n1, Rplp1, Calm1, mt-Nd4l, Selenow, Rps14, Rps29, Cox8a, Rps21, Rpsa 
    ##     Rpl26, Rpl13, mt-Atp8, Ddn, Rpl35a, Rpl13a, Rps23, Rpl9, Rps24, Rpl37 
    ## PC_ 3 
    ## Positive:  Nkain2, Slc24a2, Pde4b, St18, Prr5l, Spock3, Mbp, Plp1, Ctnna3, Rnf220 
    ##     Ypel2, Tmeff2, Dock10, St6galnac3, Dgki, Mog, Map7, Gng7, D7Ertd443e, Rgs9 
    ##     Adcy5, Mag, Klhl2, Frmd5, Trf, Phactr1, Aspa, Rarb, A330015K06Rik, Edil3 
    ## Negative:  Nrxn1, Gpc5, Gm3764, Slc1a2, Msi2, Gabrb1, Prex2, Mir99ahg, Slc1a3, Wdr17 
    ##     Luzp2, Ptprz1, Gm20713, Lsamp, Plpp3, Phkg1, Farp1, Atp1a2, Frmd4a, Rorb 
    ##     Gm6145, Bcan, Pitpnc1, Nwd1, Nhsl1, Slco1c1, Sfxn5, Npas3, Dtna, Cspg5 
    ## PC_ 4 
    ## Positive:  Dgkb, Rgs9, Rarb, Slc4a4, Stox2, Gm10754, Ryr3, Meis2, Cacnb2, Pde7b 
    ##     Dach1, Adcy5, Pard3, Strn, Foxp1, Rgs20, Actn2, Gnal, Spock3, Kcnab1 
    ##     Gli3, Gprin3, Nebl, Prkd1, Gng7, Zswim6, Phactr1, Osbpl8, Cacna2d3, Dcc 
    ## Negative:  Nrg3, Car10, Kcnh7, Oxr1, Nav3, Ptprd, Kcnj3, Kcnj6, Dpp10, Miat 
    ##     Fam155a, Rims1, Cdh12, Slc17a7, Ppm1e, Pdzrn3, Mef2c, Ralyl, Fhod3, Kcnt2 
    ##     Dlgap1, Khdrbs3, Satb2, Tmem132d, Sidt1, Ppm1l, Slc8a1, Gabbr2, Sphkap, Arpp21 
    ## PC_ 5 
    ## Positive:  Slc1a2, Nrxn1, Gpc5, Dtna, Gm3764, Wdr17, Prex2, Grm3, Lsamp, Gnao1 
    ##     Npas3, Gabrb1, Ntm, Mir100hg, Phkg1, Pcdh9, Rgs20, Plpp3, Slc1a3, Atp1a2 
    ##     Gm20713, Gm6145, Luzp2, Ptprz1, Magi2, Nwd1, Sfxn5, Tspan7, Myo6, Cspg5 
    ## Negative:  Inpp5d, Tgfbr1, Hexb, Cx3cr1, Apbb1ip, Dock8, Gm10790, Srgap2, Ly86, Ikzf1 
    ##     Siglech, Arhgap45, Lyn, Fyb, Csf1r, Gm2629, Slco2b1, Adap2, Fli1, Selplg 
    ##     Pde3b, Hpgds, Cyth4, Runx1, Mef2a, Tanc2, Csf3r, Fgd2, P2ry12, Nav2

Here we examine and visualize the PCA results by printing them out.

``` r
print(Data[["pca"]], dims = 1:5, nfeatures = 5)
```

    ## PC_ 1 
    ## Positive:  Dlg2, Fgf14, Celf2, Csmd1, Syt1 
    ## Negative:  Fth1, mt-Co1, Apoe, mt-Co3, mt-Co2 
    ## PC_ 2 
    ## Positive:  Magi2, Pcdh9, St18, Pde4b, Prr5l 
    ## Negative:  mt-Atp6, mt-Cytb, mt-Co2, mt-Co1, mt-Co3 
    ## PC_ 3 
    ## Positive:  Nkain2, Slc24a2, Pde4b, St18, Prr5l 
    ## Negative:  Nrxn1, Gpc5, Gm3764, Slc1a2, Msi2 
    ## PC_ 4 
    ## Positive:  Dgkb, Rgs9, Rarb, Slc4a4, Stox2 
    ## Negative:  Nrg3, Car10, Kcnh7, Oxr1, Nav3 
    ## PC_ 5 
    ## Positive:  Slc1a2, Nrxn1, Gpc5, Dtna, Gm3764 
    ## Negative:  Inpp5d, Tgfbr1, Hexb, Cx3cr1, Apbb1ip

Here we visualize the PCA results for the first 2 dimensions looking at
the associated with reduction components.

Function:

1.  `VizDimLoadings` This examine the top genes associated with
    reduction components, but componet spread.

``` r
VizDimLoadings(Data, dims = 1:2, reduction = "pca")
```
![VizDim-1](https://github.com/navinlabcode/CSHL_workshops/assets/137085081/27562778-0f33-4024-9595-5594ad232af5)

This next visualization is the most standard method of looking at these
items.

Function:

1.  `DimPlot` Plots the PCA for the first components.

``` r
DimPlot(Data, reduction = "pca") + NoLegend()
```
![DimPlot-1](https://github.com/navinlabcode/CSHL_workshops/assets/137085081/20d89ae7-1f68-4fbf-8a37-d67bb22bef1b)

This next visualization examined the top genes that are differential
expressed in the for the first nine Principle components. This example
used 500 cells and you can see the move variable balanced selection for
either end of the expression.

Function:

1.  `DimHeatmap` this shows the different genes expressed at the
    different edges of each principle components.

``` r
DimHeatmap(Data, dims = 1:9, cells = 500, balanced = TRUE)
```
![DimHeatmap_9, -1](https://github.com/navinlabcode/CSHL_workshops/assets/137085081/3a4bd94b-2332-4a6e-b165-b5affb5fbcbf)

## Determine best dims

One issue that usually occurs is selecting the best dimensions the
number of dims to be used. if you examine the curve for a single sample
you might see more of slow progression.

Function: 1. `ElbowPlot` this plots the standard dev of the PCA to try.
You can actually change which type of reduction you use too. In theory
You want to select where it starts to bend.

``` r
ElbowPlot(Data, ndims = 50)
```
![ElbowPlot-1](https://github.com/navinlabcode/CSHL_workshops/assets/137085081/28ad3b43-417a-4232-9620-1f0768427020)

## Cluster

Here we find the neighbors using the selected number of dims.

Function:

1.`FindNeighbors` find it based on graph that was used, with a specific
metric. It runs through multiple set up. You can adjust a few items here
such as metric - the distant standard used is euclidean.

``` r
dim <- 10
Data <- FindNeighbors(Data, dims = 1:dim)
```

    ## Computing nearest neighbor graph

    ## Computing SNN

For clustering in the paper they use a specific resolution.

``` r
low_res <- 0.1
mid_res <- 0.5
high_res <- 0.8
```

Find the clusters for the three different resolutions. Function:

1.  `FindClusters` based on the resolution.

Setting resolution basically find resolution and adjust.

``` r
Data <- FindClusters(Data, resolution = c(low_res, mid_res, high_res))
```

    ## Modularity Optimizer version 1.3.0 by Ludo Waltman and Nees Jan van Eck
    ## 
    ## Number of nodes: 7377
    ## Number of edges: 237277
    ## 
    ## Running Louvain algorithm...
    ## Maximum modularity in 10 random starts: 0.9757
    ## Number of communities: 9
    ## Elapsed time: 0 seconds
    ## Modularity Optimizer version 1.3.0 by Ludo Waltman and Nees Jan van Eck
    ## 
    ## Number of nodes: 7377
    ## Number of edges: 237277
    ## 
    ## Running Louvain algorithm...
    ## Maximum modularity in 10 random starts: 0.9315
    ## Number of communities: 17
    ## Elapsed time: 0 seconds
    ## Modularity Optimizer version 1.3.0 by Ludo Waltman and Nees Jan van Eck
    ## 
    ## Number of nodes: 7377
    ## Number of edges: 237277
    ## 
    ## Running Louvain algorithm...
    ## Maximum modularity in 10 random starts: 0.9105
    ## Number of communities: 17
    ## Elapsed time: 0 seconds

Create the Umap visualization based on the paper dims.

**Note** that it is important items to keep in mind is that you can
change a lot of how items can such as spread.

**Note** that the seed can change out the outcome.

**Note** other parameters some will use to adjust get the “best umap
graph” include but are not limited to `n.neighbors`, `n.epochs`,
`min.dist` and `spread`.

You can used functions like group.by to provide splitting.

``` r
Data <- RunUMAP(Data, dims = 1:dim)
```

    ## 13:13:28 UMAP embedding parameters a = 0.9922 b = 1.112

    ## 13:13:28 Read 7377 rows and found 10 numeric columns

    ## 13:13:28 Using Annoy for neighbor search, n_neighbors = 30

    ## 13:13:28 Building Annoy index with metric = cosine, n_trees = 50

    ## 0%   10   20   30   40   50   60   70   80   90   100%

    ## [----|----|----|----|----|----|----|----|----|----|

    ## **************************************************|
    ## 13:13:29 Writing NN index file to temp file /var/folders/6l/7tj9ywtj05jgn1kxv3xmm2pctcz_57/T//RtmpwE0RLF/file44da4f87e9f5
    ## 13:13:29 Searching Annoy index using 1 thread, search_k = 3000
    ## 13:13:30 Annoy recall = 100%
    ## 13:13:30 Commencing smooth kNN distance calibration using 1 thread with target n_neighbors = 30
    ## 13:13:31 Initializing from normalized Laplacian + noise (using RSpectra)
    ## 13:13:32 Commencing optimization for 500 epochs, with 299186 positive edges
    ## 13:13:38 Optimization finished

### Resolution

``` r
DimPlot(Data, reduction = "umap", group.by = paste0("SCT_snn_res.", c(low_res, mid_res,
    high_res)))
```

![low_res_cluster, -1](https://github.com/navinlabcode/CSHL_workshops/assets/137085081/a085d8cf-9cf4-4119-9b22-5da9e100515c)

## save the your rds object

``` r
## save the rds object
saveRDS(Data, "MouseBrain_snRNA.rds")

## load the rds object
Data <- readRDS(file = "/volumes/USR3/ctang4/CSHL/RMD/MouseBrain_snRNA.rds")
```

## Differentially Genes

One of the major parts of single cell analysis is the differential
expression (DE) between clusters or groups.

In this case we can example what the DE analysis between 2 groups is.
The default is examining a single clusters against all other clusters.

``` r
## choose the resolution for DE
Idents(Data) <- Data$SCT_snn_res.0.1

## find markers for each cluster
Data.markers <- FindAllMarkers(Data, only.pos = TRUE)
```

    ## Calculating cluster 0

    ## For a (much!) faster implementation of the Wilcoxon Rank Sum Test,
    ## (default method for FindMarkers) please install the presto package
    ## --------------------------------------------
    ## install.packages('devtools')
    ## devtools::install_github('immunogenomics/presto')
    ## --------------------------------------------
    ## After installation of presto, Seurat will automatically use the more 
    ## efficient implementation (no further action necessary).
    ## This message will be shown once per session

    ## Calculating cluster 1

    ## Calculating cluster 2

    ## Calculating cluster 3

    ## Calculating cluster 4

    ## Calculating cluster 5

    ## Calculating cluster 6

    ## Calculating cluster 7

    ## Calculating cluster 8

``` r
Data.markers %>%
    group_by(cluster) %>%
    dplyr::filter(avg_log2FC > 1) %>%
    slice_head(n = 10) %>%
    ungroup() -> top10

DoHeatmap(object = Data, features = top10$gene) + theme(axis.text.y = element_text(size = 6))
```
![FindSelectMarkers-1](https://github.com/navinlabcode/CSHL_workshops/assets/137085081/a9b68b8e-5f70-40dc-a567-cb094199a5d9)

## Cell Type Annotation

### automatic assignment based on top genes

We will take SingleR here to automatic annotation our integrated data,
which compares cells in a new dataset against curated reference profiles
of known cell types, assigning each new cell to the reference type that
its expression profile is most similar to.
(<https://bioconductor.org/books/release/SingleRBook/>)

The reference we used is a large-scale single-cell RNA sequencing
(RNA-seq) to classify cells in the mouse somatosensory cortex and
hippocampal CA1 region (<https://pubmed.ncbi.nlm.nih.gov/25700174/>).

``` r
## reference prepare
sceZ <- ZeiselBrainData()
sceZ <- logNormCounts(sceZ)

sceZ  ## note, it's SingleCellExperiment class
```

    ## class: SingleCellExperiment 
    ## dim: 20006 3005 
    ## metadata(0):
    ## assays(2): counts logcounts
    ## rownames(20006): Tspan12 Tshz1 ... mt-Rnr1 mt-Nd4l
    ## rowData names(1): featureType
    ## colnames(3005): 1772071015_C02 1772071017_G12 ... 1772066098_A12
    ##   1772058148_F03
    ## colData names(10): tissue group # ... level2class sizeFactor
    ## reducedDimNames(0):
    ## mainExpName: gene
    ## altExpNames(2): repeat ERCC

``` r
## check its celltype at different level
table(sceZ$level1class)
```

    ## 
    ## astrocytes_ependymal    endothelial-mural         interneurons 
    ##                  224                  235                  290 
    ##            microglia     oligodendrocytes        pyramidal CA1 
    ##                   98                  820                  939 
    ##         pyramidal SS 
    ##                  399

``` r
## testing dataset prepare
Data  ## our data is in Seurat Class with mulitple assay
```

    ## An object of class Seurat 
    ## 44153 features across 7377 samples within 2 assays 
    ## Active assay: SCT (21415 features, 3000 variable features)
    ##  3 layers present: counts, data, scale.data
    ##  1 other assay present: RNA
    ##  2 dimensional reductions calculated: pca, umap

``` r
Data_SR <- as.SingleCellExperiment(Data, assay = "RNA")  ## Seurat -> SingleCellExperiment, prefer raw counts

## celltype prediction
Pred_L1_Data_SR <- SingleR(test = Data_SR, ref = sceZ, labels = sceZ$level1class,
    assay.type.test = 1, de.method = "wilcox")
table(Pred_L1_Data_SR$labels)
```

    ## 
    ## astrocytes_ependymal    endothelial-mural         interneurons 
    ##                  841                   54                  727 
    ##            microglia     oligodendrocytes        pyramidal CA1 
    ##                  295                 1225                  560 
    ##         pyramidal SS 
    ##                 3675

``` r
## cellstate prediction
Pred_L2_Data_SR <- SingleR(test = Data_SR, ref = sceZ, labels = sceZ$level2class,
    assay.type.test = 1, de.method = "wilcox")
table(Pred_L2_Data_SR$labels)
```

    ## 
    ##    (none)    Astro1    Astro2   CA1Pyr1   CA1Pyr2 CA1PyrInt   CA2Pyr2   Choroid 
    ##        70        91       545       109         8      1446        20        55 
    ##   ClauPyr     Epend      Int1     Int10     Int11     Int12     Int13     Int14 
    ##        38         6        36        36        25        19        65        30 
    ##     Int15     Int16      Int2      Int3      Int4      Int5      Int6      Int7 
    ##         5        23       151       151        17         3         5         9 
    ##      Int9      Mgl1      Mgl2    Oligo1    Oligo2    Oligo3    Oligo4    Oligo5 
    ##        16        72       277        27       792        74         5       195 
    ##    Oligo6     Peric      Pvm1      Pvm2   S1PyrDL  S1PyrL23   S1PyrL4   S1PyrL5 
    ##       108        28         6        19       176      1110       681       360 
    ##  S1PyrL5a   S1PyrL6  S1PyrL6b    SubPyr     Vend1     Vend2      Vsmc 
    ##        81       293         9        42         2        35         6

``` r
## Assign the predictions
table(rownames(Pred_L1_Data_SR) == colnames(Data))
```

    ## 
    ## TRUE 
    ## 7377

``` r
Data$Label_SingleR_L1 <- Pred_L1_Data_SR$labels
table(rownames(Pred_L2_Data_SR) == colnames(Data))
```

    ## 
    ## TRUE 
    ## 7377

``` r
Data$Label_SingleR_L2 <- Pred_L2_Data_SR$labels

## check labels on UMAP
P_L1 <- DimPlot(Data, reduction = "umap", group.by = "Label_SingleR_L1", label = TRUE, repel=TRUE) +
    theme(legend.position = "none")
P_L2 <- DimPlot(Data, reduction = "umap", group.by = "Label_SingleR_L2", label = TRUE, repel=TRUE) +
    theme(legend.position = "none")
P_L1 + P_L2
```
<img width="1595" alt="image" src="https://github.com/navinlabcode/CSHL_workshops/assets/137085081/f9d0f78e-8b04-4f52-a916-2a7228fc5447">

## Exam the largest (or any) cell-type at higher resolution
``` r

### subset the largest group -- pyramidal CA1
Idents(Data) <- Data$Label_SingleR_L1
table(Idents(Data))

pyramidal_SS_indices <- WhichCells(Data, idents = c("pyramidal SS"))
P_L3 <- DimPlot(Data, reduction = "umap",  label = TRUE, cells.highlight = pyramidal_SS_indices, cols.highlight = "red")
P_L1 + P_L3
```
<img width="1596" alt="image" src="https://github.com/navinlabcode/CSHL_workshops/assets/137085081/74a68279-1ca2-42c0-9e47-95f3aa970dd9">

### re-cluster the pyramidal SS
``` r

Data_pyramidalSS <- subset(x = Data, subset = Label_SingleR_L1 == "pyramidal SS")

Data_pyramidalSS <- FindNeighbors(Data_pyramidalSS, dims = 1:10)
Data_pyramidalSS <- FindClusters(Data_pyramidalSS, resolution = 0.1)
Data_pyramidalSS <- RunUMAP(Data_pyramidalSS, dims = 1:10, reduction.name = "umap.cca.SS")


P_Data_pyramidalSS <- DimPlot(Data_pyramidalSS, label = TRUE, repel=TRUE ) + theme(legend.position="none")
P_Data_pyramidalSS_L2 <- DimPlot(Data_pyramidalSS, group.by = "Label_SingleR_L2", label = TRUE, repel=TRUE ) + theme(legend.position="none")

P_Data_pyramidalSS + P_Data_pyramidalSS_L2
```
<img width="1596" alt="image" src="https://github.com/navinlabcode/CSHL_workshops/assets/137085081/28855243-78bc-4d2a-a3d0-9edd34185d2a">

## Manual assignment/refine based on top genes (Canonical Genes )

Often it is good to have a some genes that you expect to be high in
specific clusters based on literate.

**Note** that depending on your cell types, organ type and whether you
are looking at single cell or single nuclei and what species you are
looking at the expect gene list might change.

However, it is good to have an idea what you want to look at first. Not
so much as a guide, but more as a sanity check.

For example if you do FACs sorting for example CD45+ you expect that
will have enrichment for various types of white blood cells,
particularly T cells and B cells. Therefore it is good to have both
markers for what you expect to be there and what you expect to be
removed namely you expect to have less Endothelial and Epithelial genes.

``` r

brainspan_markers=list()
brainspan_markers[["GABAergic"]]=c("Gad1","Gad2","Slc32a1")  ## **
brainspan_markers[["Glutamatergic"]]=c("Slc17a7","Lamp5","Rorb","Fezf2")  ## **
brainspan_markers[["Granule"]]=c("Zic1","Neurod1","Etv1")
brainspan_markers[["Astrocytes"]]=c("Aqp4","Aldh1l1","Gfap")
brainspan_markers[["OPC"]]=c("Pdgfra","Cspg4")
brainspan_markers[["Oligodendrocyte"]]=c("Opalin","Prox1","Olig1","Mbp")
brainspan_markers[["Microglia"]]=c("Fyb","C1qa","C1qc")
brainspan_markers[["Endothelial"]]=c("Cldn5") 
brainspan_markers 
features<-llply(brainspan_markers, unlist) #lets put it into a grouped format for seurat plotting


plt_Orig <- DotPlot(Data,features, dot.scale = 10,cluster.idents = TRUE, group.by= "SCT_snn_res.0.1") +  RotatedAxis()
plt_SingleR <-DotPlot(Data,features, dot.scale = 10,cluster.idents = TRUE) + RotatedAxis()
plt_Orig + plt_SingleR +  plot_layout(ncol = 1)

```
<img width="1602" alt="image" src="https://github.com/navinlabcode/CSHL_workshops/assets/137085081/cf6e5d1a-cdef-4496-bd09-fc7d71441b5a">

**Note** Combining SingleR and Canonical Markers could improve the
confidence in cell type identification

### Violin plot

Often there are a few genes that we like to examine based on canonical
markers You can do this for other genes and cell type as well.

``` r
VlnPlot(Data, features = brainspan_markers[["GABAergic"]], group.by= "SCT_snn_res.0.1")
```
<img width="1542" alt="image" src="https://github.com/navinlabcode/CSHL_workshops/assets/137085081/8bde7da9-78cc-4241-b452-8c2f067bc738">

### feature plot

This plots a umap but colors the item based on the number. Color scale
and what assay is ploted can be changed among other items.

``` r
FeaturePlot(Data, features = brainspan_markers[["GABAergic"]], ncol=3)
```
<img width="1589" alt="image" src="https://github.com/navinlabcode/CSHL_workshops/assets/137085081/98315797-32d0-42b7-b549-6c2a17555bdb">

### Heatmaps Plots

``` r 
## DoHeatmap(subset(Data, downsample = 5000), features = brainspan_markers[["GABAergic"]], size = 3, group.by= "SCT_snn_res.0.1") ## downsample if data size too larger
DoHeatmap(Data, features = brainspan_markers[["GABAergic"]], size = 3, group.by= "SCT_snn_res.0.1")
```
<img width="1557" alt="image" src="https://github.com/navinlabcode/CSHL_workshops/assets/137085081/0f043112-6a6d-4574-9f74-2ded206a7c75">


## Cluster Naming Manual

You can manually assign cluster names. Using this features, but some of
labels are more difficult than others.

For example just based on what we have looked you might start the
preliminary labeling as this.

However this is likely not enough. There items you might want to remove,
or change. And some cell types will not show up when you have so few
cells. Which is why often this labeling step is left more for the later
items, while you can get started it might not be the best labels to
start.

``` r
brainspan_markers
```

    ## $GABAergic
    ## [1] "Gad1"    "Gad2"    "Slc32a1"
    ## 
    ## $Glutamatergic
    ## [1] "Slc17a7" "Lamp5"   "Rorb"    "Fezf2"  
    ## 
    ## $Granule
    ## [1] "Zic1"    "Neurod1" "Etv1"   
    ## 
    ## $Astrocytes
    ## [1] "Aqp4"    "Aldh1l1" "Gfap"   
    ## 
    ## $OPC
    ## [1] "Pdgfra" "Cspg4" 
    ## 
    ## $Oligodendrocyte
    ## [1] "Opalin" "Prox1"  "Olig1"  "Mbp"   
    ## 
    ## $Microglia
    ## [1] "Fyb"  "C1qa" "C1qc"
    ## 
    ## $Endothelial
    ## [1] "Cldn5"

``` r
new.cluster.ids <- c("Glutamatergic_0", "GABAergic_1", "GABAergic_2", "Oligodendrocyte_3",
    "Astrocytes_4", "Microglia_5", "GABAergic_6", "OPC_7", "Glutamatergic_8")

Idents(Data) <- Data$SCT_snn_res.0.1
names(new.cluster.ids) <- levels(Data)

Data <- RenameIdents(Data, new.cluster.ids)
DimPlot(Data, reduction = "umap", label = TRUE, pt.size = 0.5) + NoLegend()
```
![manu_clusters_names-1](https://github.com/navinlabcode/CSHL_workshops/assets/137085081/39a4bcc4-a96d-40ba-9310-3571dcdd24c4)

## MouseBrain Canonical Marker

``` r
# Neural
Neural_genes <- c("Cadm2", "Pcdh9", "Syt1", "Dlg2", "Dlgap1", "Negr1", "Fgf14")
# Oligodendrocyte
OLigo_genes <- c("Mbp", "Plp1", "Enpp2", "Mag", "Mog", "Cldn11", "Mal")
# Astrocytes
Astro_genes <- c("Slc39a12", "Pla2g7", "Htra1", "Ptprz1", "Ttyh1", "Prdx6")
# Microglial
Microglial_genes <- c("Hexb", "C1qa", "C1qb", "C1qc", "Lgmn", "Csf1r", "Ctss")
# Purkinje
Purkinje_genes <- c("Auts2", "Foxp2", "Ebf1", "Grid2", "Dner", "Khdrsb2")
# Ependymal
Ependymal_genes <- c("Dynlrb2", "Tmem212", "Rsph1", "Foxj1", "Rarres2", "Tmem47")
# Hypendymal
Hypendymal_genes <- c("Rmst", "Epha7", "Zfhx4", "Efnb3", "Zic4", "Wls")
# Choroid
Choroid_genes <- c("Rbm47", "Htr2c", "Enpp2", "Ttr", "Fras1", "Glis3")
# Endothelial Mural
Mural_genes <- c("Adap2", "Pdgfrb", "Pde8b", "Myo1b", "Rbpms", "Dlc1")
# Endothelial Stalk
Stalk_genes <- c("Slco1a4", "Adgrl4", "Abcg2", "Nostrin", "Cldn5", "Ptprb")
#########################################################################

# Granular neuron types - Location (Suggest to just use Cerbral cortex,
# thalamus and hypothalamus markers) Cerebellar granule cell - Cerebellum
CBgranular_genes <- c("Kcnd2", "Grik2", "Fgf14", "Chn2", "Tenm1", "Olfm3", "Astn2")  #Not present in this section
# Cerebellar golgi cell - Cerebellum
CBgolgi_genes <- c("Sgcd", "Lgi2", "Megf11", "Elavl2", "Cacna1d", "Fgf13", "Cdh4")  #Not present in this section
# Unipolar brush cell - Cerebral cortex and Cochlear nucleus
CTX_CN_UBC_genes <- c("Unc5c", "Tmem108", "Nnat", "Marchf1", "Ccser1", "Sorbs2")
# Cerebral cortex neuron
CTXneuron_genes <- c("Vamp2", "Selenow", "Grin2b", "Snap25", "Atp6v1g2", "Norad",
    "Syp")
# Hippocamal neuron
HIPneuron_genes <- c("Ncdn", "Ppfia2", "Rfx3", "Ahcyl2", "Epha7")
# Cortical Interneuron
CTXInterneuron_genes <- c("Galntl6", "Gad2", "Nap1l5", "Grip1", "Tspyl4", "Cplx1")
# Medium Spiny neuron
CTX_TH_MSN_genes <- c("Rarb", "Snhg14", "Rian", "Rgs9", "Ryr3", "Gnal")
Pallium_spiny_genes <- c("Ppp1r1b")
# Cajal-Retzius cells
CTX_HIP_CRC_genes <- c("Ndnf", "Reln", "Ramp1", "Thsd7b", "Fat3", "Kcnb2")
# Excitary projection neurons
EP_genes <- c("Tbr1", "Neurod6", "Satb2")
# Hypothalamus
HY_genes <- c("Nkx2-1", "Sim1", "Lhx6", "Lhx8")
# Thalamus
TH_genes <- c("Tcf7l2", "Six3", "Plekhg1")
# Midbrain and Pontine neurons
MBP_genes <- c("Otx2", "Gata3", "Pax5", "Pax7", "Sox14")
#########################################################################

# Granular cell types - Neurotransmitters GABAergic neurons
GABAergic_genes <- c("Slc32a1", "Gabra1", "Gad2", "Galntl6", "Grip1", "Gbx1")
# Glutamergic neurons
Glutamate_genes <- c("Slc17a6", "Slc17a7", "Slc17a8", "Arpp21", "Car10", "Sv2b",
    "Camk4", "Pcsk2", "Brinp1")
# Cholinergic neurons
Choline_genes <- c("Chat", "Slc18a3", "Tbx20", "Chrnb3", "Nppb", "Ush1c", "Npy4r")
# Dopaminergic neurons
Dopa_genes <- c("Slc6a3", "Chrna6", "Gucy2c", "Aldh1a7", "Tdh")
# Serotonin neurons
Sero_genes <- c("Slc6a4", "Tph2")  #not in this section
# Noradrenergic neurons
Noradren_genes <- c("Slc6a2", "Dbh")  #not in this section
# Use oligo, astro, endo cells as non-neuronal cells
```

### BreastCancer canonical Markers

``` r
# Non Immune Endothelial
Endo_genes <- c("CDH5", "VWF", "PECAM1", "ESAM", "THBD", "CD36", "CD34", "HEG1")
# Epithelial
Epi_genes <- c("EPCAM", "KRT5", "KRT17", "KRT18", "KRT19", "KRT8", "KRT14")  #'KRT6'
# Basal
Basal_genes <- c("KRT14", "KRT17", "KRT5")
# LumHR
LumHR_genes <- c("KRT18", "KRT8", "KRT19")
# LumHR
LumSec_genes <- c("KRT15", "KRT23", "KRT16", "KRT7")
kartins <- c(Basal_genes, LumHR_genes, LumHR_genes)
# Adipose
Adipo_genes <- c("APMAP", "ADIPOQ", "ADIPOQ-AS1", "TPRA1")
# Fibroblast Genes
Fibro_genes <- c("COL1A1", "LUM", "FBLN1", "DCN", "FBN1", "COL1A2", "PCOLCE")
non_immune_genes <- c(Endo_genes, Epi_genes, Adipo_genes, Fibro_genes)
######################################################################### Immune
######################################################################### and
######################################################################### lymphocytes
######################################################################### T-cells
Tcell_genes <- c("CD3D", "CD4", "CD8A", "TRAC", "TRBC1", "TRBC2", "IL7R", "CD96")
# B-cells
Bcell_genes <- c("CD19", "MS4A1", "CD79A", "CD79B", "BANK1", "SEL1L3", "IGHM", "IGLC3")
# NK killer cells
NKill_genes <- c("NKG7", "GNLY", "CTSW")
# General Immune genes
Immun_genes <- c("PTPRC", "SRGN", "TYROBP")  # double check

lymphocytes_cluster_genes <- c(Tcell_genes, Bcell_genes, NKill_genes, Immun_genes)
######################################################################### Myeloid
myeloid_genes <- c("FCER1G", "ITGAM", "FCGR3A")  # the CD1c+ myeloid DCs, the CD141+ myeloid DCs and the CD303+ 
# Red Blood Cells
RedBld_genes <- c("HBA1", "HBA2", "HBB")
# Macrophages
Macro_genes <- c("CD14", "CD68", "CD163", "C1QA", "C1QB", "MRC1", "MSR1", "MS4A7")
# Monocytes
Monoc_genes <- c("LST1", "FCGR3A", "AIF1", "MAFB", "MS4A6A", "ANPEP", "LYZ")
# Dendrite genes
Dendr_genes <- c("LILRA4", "IRF7", "CLEC9A", "CD1C", "TCF4")
myeloid_cluster_genes <- c(myeloid_genes, RedBld_genes, Macro_genes, Monoc_genes,
    Dendr_genes)
```

## Session Information

For reproducible research one item to keep in mind it always knowing
what packages you used so someone else can use it. Therefore, a good
function and method is to always output this at the end of your sessions
to you know what you did and had.

``` r
sessionInfo()
```

    ## R version 4.4.1 (2024-06-14)
    ## Platform: aarch64-apple-darwin20
    ## Running under: macOS Ventura 13.6.7
    ## 
    ## Matrix products: default
    ## BLAS:   /Library/Frameworks/R.framework/Versions/4.4-arm64/Resources/lib/libRblas.0.dylib 
    ## LAPACK: /Library/Frameworks/R.framework/Versions/4.4-arm64/Resources/lib/libRlapack.dylib;  LAPACK version 3.12.0
    ## 
    ## locale:
    ## [1] en_US.UTF-8/en_US.UTF-8/en_US.UTF-8/C/en_US.UTF-8/en_US.UTF-8
    ## 
    ## time zone: America/Chicago
    ## tzcode source: internal
    ## 
    ## attached base packages:
    ## [1] stats4    stats     graphics  grDevices utils     datasets  methods  
    ## [8] base     
    ## 
    ## other attached packages:
    ##  [1] scater_1.32.0               scuttle_1.14.0             
    ##  [3] scRNAseq_2.18.0             SingleCellExperiment_1.26.0
    ##  [5] SingleR_2.6.0               SummarizedExperiment_1.34.0
    ##  [7] Biobase_2.64.0              GenomicRanges_1.56.1       
    ##  [9] GenomeInfoDb_1.40.1         IRanges_2.38.0             
    ## [11] S4Vectors_0.42.0            BiocGenerics_0.50.0        
    ## [13] MatrixGenerics_1.16.0       matrixStats_1.3.0          
    ## [15] SeuratWrappers_0.3.5        Seurat_5.1.0               
    ## [17] SeuratObject_5.0.2          sp_2.1-4                   
    ## [19] plyr_1.8.9                  patchwork_1.2.0            
    ## [21] ggplot2_3.5.1               dplyr_1.1.4                
    ## [23] flexdashboard_0.6.2         knitr_1.47                 
    ## 
    ## loaded via a namespace (and not attached):
    ##   [1] ProtGenerics_1.36.0       spatstat.sparse_3.1-0    
    ##   [3] bitops_1.0-7              webshot_0.5.5            
    ##   [5] httr_1.4.7                RColorBrewer_1.1-3       
    ##   [7] tools_4.4.1               sctransform_0.4.1        
    ##   [9] alabaster.base_1.4.1      utf8_1.2.4               
    ##  [11] R6_2.5.1                  HDF5Array_1.32.0         
    ##  [13] lazyeval_0.2.2            uwot_0.2.2               
    ##  [15] rhdf5filters_1.16.0       withr_3.0.0              
    ##  [17] gridExtra_2.3             progressr_0.14.0         
    ##  [19] cli_3.6.3                 formatR_1.14             
    ##  [21] spatstat.explore_3.2-7    fastDummies_1.7.3        
    ##  [23] labeling_0.4.3            alabaster.se_1.4.1       
    ##  [25] sass_0.4.9                spatstat.data_3.1-2      
    ##  [27] ggridges_0.5.6            pbapply_1.7-2            
    ##  [29] Rsamtools_2.20.0          R.utils_2.12.3           
    ##  [31] parallelly_1.37.1         limma_3.60.3             
    ##  [33] rstudioapi_0.16.0         RSQLite_2.3.7            
    ##  [35] generics_0.1.3            BiocIO_1.14.0            
    ##  [37] ica_1.0-3                 spatstat.random_3.2-3    
    ##  [39] Matrix_1.7-0              ggbeeswarm_0.7.2         
    ##  [41] fansi_1.0.6               abind_1.4-5              
    ##  [43] R.methodsS3_1.8.2         lifecycle_1.0.4          
    ##  [45] edgeR_4.2.0               yaml_2.3.8               
    ##  [47] rhdf5_2.48.0              SparseArray_1.4.8        
    ##  [49] BiocFileCache_2.12.0      Rtsne_0.17               
    ##  [51] grid_4.4.1                blob_1.2.4               
    ##  [53] dqrng_0.4.1               promises_1.3.0           
    ##  [55] ExperimentHub_2.12.0      crayon_1.5.3             
    ##  [57] miniUI_0.1.1.1            lattice_0.22-6           
    ##  [59] beachmat_2.20.0           cowplot_1.1.3            
    ##  [61] GenomicFeatures_1.56.0    KEGGREST_1.44.1          
    ##  [63] metapod_1.12.0            pillar_1.9.0             
    ##  [65] rjson_0.2.21              future.apply_1.11.2      
    ##  [67] codetools_0.2-20          leiden_0.4.3.1           
    ##  [69] glue_1.7.0                data.table_1.15.4        
    ##  [71] remotes_2.5.0             vctrs_0.6.5              
    ##  [73] png_0.1-8                 gypsum_1.0.1             
    ##  [75] spam_2.10-0               gtable_0.3.5             
    ##  [77] cachem_1.1.0              xfun_0.45                
    ##  [79] S4Arrays_1.4.1            mime_0.12                
    ##  [81] survival_3.7-0            bluster_1.14.0           
    ##  [83] statmod_1.5.0             fitdistrplus_1.1-11      
    ##  [85] ROCR_1.0-11               nlme_3.1-165             
    ##  [87] bit64_4.0.5               alabaster.ranges_1.4.1   
    ##  [89] filelock_1.0.3            RcppAnnoy_0.0.22         
    ##  [91] bslib_0.7.0               irlba_2.3.5.1            
    ##  [93] vipor_0.4.7               KernSmooth_2.23-24       
    ##  [95] colorspace_2.1-0          DBI_1.2.3                
    ##  [97] ggrastr_1.0.2             tidyselect_1.2.1         
    ##  [99] bit_4.0.5                 compiler_4.4.1           
    ## [101] curl_5.2.1                httr2_1.0.1              
    ## [103] BiocNeighbors_1.22.0      hdf5r_1.3.10             
    ## [105] DelayedArray_0.30.1       plotly_4.10.4            
    ## [107] rtracklayer_1.64.0        scales_1.3.0             
    ## [109] lmtest_0.9-40             rappdirs_0.3.3           
    ## [111] stringr_1.5.1             digest_0.6.36            
    ## [113] goftest_1.2-3             spatstat.utils_3.0-5     
    ## [115] alabaster.matrix_1.4.1    rmarkdown_2.27           
    ## [117] XVector_0.44.0            htmltools_0.5.8.1        
    ## [119] pkgconfig_2.0.3           sparseMatrixStats_1.16.0 
    ## [121] highr_0.11                dbplyr_2.5.0             
    ## [123] fastmap_1.2.0             ensembldb_2.28.0         
    ## [125] rlang_1.1.4               htmlwidgets_1.6.4        
    ## [127] UCSC.utils_1.0.0          shiny_1.8.1.1            
    ## [129] DelayedMatrixStats_1.26.0 farver_2.1.2             
    ## [131] jquerylib_0.1.4           zoo_1.8-12               
    ## [133] jsonlite_1.8.8            BiocParallel_1.38.0      
    ## [135] R.oo_1.26.0               BiocSingular_1.20.0      
    ## [137] RCurl_1.98-1.14           magrittr_2.0.3           
    ## [139] GenomeInfoDbData_1.2.12   dotCall64_1.1-1          
    ## [141] Rhdf5lib_1.26.0           munsell_0.5.1            
    ## [143] Rcpp_1.0.12               viridis_0.6.5            
    ## [145] reticulate_1.38.0         stringi_1.8.4            
    ## [147] alabaster.schemas_1.4.0   zlibbioc_1.50.0          
    ## [149] MASS_7.3-61               AnnotationHub_3.12.0     
    ## [151] parallel_4.4.1            listenv_0.9.1            
    ## [153] ggrepel_0.9.5             deldir_2.0-4             
    ## [155] Biostrings_2.72.1         splines_4.4.1            
    ## [157] tensor_1.5                locfit_1.5-9.10          
    ## [159] igraph_2.0.3              spatstat.geom_3.2-9      
    ## [161] RcppHNSW_0.6.0            reshape2_1.4.4           
    ## [163] ScaledMatrix_1.12.0       BiocVersion_3.19.1       
    ## [165] XML_3.99-0.16.1           evaluate_0.24.0          
    ## [167] scran_1.32.0              BiocManager_1.30.23      
    ## [169] httpuv_1.6.15             RANN_2.6.1               
    ## [171] tidyr_1.3.1               purrr_1.0.2              
    ## [173] polyclip_1.10-6           alabaster.sce_1.4.0      
    ## [175] future_1.33.2             scattermore_1.2          
    ## [177] rsvd_1.0.5                xtable_1.8-4             
    ## [179] restfulr_0.0.15           AnnotationFilter_1.28.0  
    ## [181] RSpectra_0.16-1           later_1.3.2              
    ## [183] viridisLite_0.4.2         tibble_3.2.1             
    ## [185] beeswarm_0.4.0            memoise_2.0.1            
    ## [187] AnnotationDbi_1.66.0      GenomicAlignments_1.40.0 
    ## [189] cluster_2.1.6             globals_0.16.3
