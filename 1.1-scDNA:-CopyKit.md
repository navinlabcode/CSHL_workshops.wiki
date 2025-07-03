# Welcome to the single cell DNA Workshop!

## Overview

The goal of *CopyKit* is to help you analyze single cell DNA sequencing
datasets for copy number.

This tutorial presents an example workflow of *CopyKit*. Detailed
information for methods used of each function can be found in [*CopyKit*
user guide](https://navinlabcode.github.io/CopyKit-UserGuide/).

## Installation

1.  Install the stable or development version from
    [github](https://github.com/navinlabcode/copykit) using `devtools`.
    Note that knn smoothing is only available in development version.

2.  Install from package archive files, download `v0.1.3`
    [here](https://github.com/navinlabcode/copykit/archive/refs/tags/v0.1.3.tar.gz).

<!-- -->

    devtools::install_github("navinlabcode/copykit")
    devtools::install_github("navinlabcode/copykit@devel")

Check version and load libraries.

    packageVersion("copykit")

    ## [1] '0.1.3'

    library(copykit)
    library(knitr)


## Parallelization

Whenever possible, *CopyKit* uses the
[BiocParallel](https://www.bioconductor.org/packages/devel/bioc/vignettes/BiocParallel/inst/doc/Introduction_To_BiocParallel.pdf)
framework.

    library(BiocParallel)
    n_threads <- 8
    register(MulticoreParam(workers = n_threads, progressbar = F), default = T)

Confirm parameters:

    bpparam()

    ## class: MulticoreParam
    ##   bpisup: FALSE; bpnworkers: 8; bptasks: 0; bpjobname: BPJOB
    ##   bplog: FALSE; bpthreshold: INFO; bpstopOnError: TRUE
    ##   bpRNGseed: ; bptimeout: NA; bpprogressbar: FALSE
    ##   bpexportglobals: TRUE; bpexportvariables: FALSE; bpforceGC: FALSE
    ##   bpfallback: TRUE
    ##   bplogdir: NA
    ##   bpresultdir: NA
    ##   cluster type: FORK

## Segmentation

Run CBS segmentation from bam files.

This part takes more than 10 mins depending on the sample size thus will
be skipped in the workshop.

    tumor <- runVarbin(
      dir = "~/path/to/bam/files/",
      genome = "hg38",
      resolution = "220kb", # c("220kb", "55kb", "110kb", "195kb", "280kb", "500kb", "1Mb", "2.8Mb")
      remove_Y = FALSE,
      is_paired_end = FALSE,
      seed = 17,
      BPPARAM = bpparam()
    )

An example of basic segmentation and metric calculation of sequencing
data from mock data generated from the built-in simulator.

    copykit_obj <- mock_bincounts(ncells = 5,
                                  ncells_diploid = 1,
                                  position_gain = c(1,5,1000))

    ## Running variance stabilization transformation: ft

    ## Smoothing outlier bins.

    ## Running segmentation algorithm: CBS for genome hg38

    ## Merging levels.

    ## Done.

    copykit_obj <- runMetrics(copykit_obj)

    ## Calculating overdispersion.

    ## Counting breakpoints.

    ## Done.

Calculated metric was stored in `colData` and can be visualized using
`plotMetrics()`.

    kable(colData(copykit_obj))

<table>
<thead>
<tr>
<th style="text-align: left;"></th>
<th style="text-align: left;">sample</th>
<th style="text-align: left;">ground_truth</th>
<th style="text-align: right;">overdispersion</th>
<th style="text-align: right;">breakpoint_count</th>
</tr>
</thead>
<tbody>
<tr>
<td style="text-align: left;">V1</td>
<td style="text-align: left;">V1</td>
<td style="text-align: left;">FALSE</td>
<td style="text-align: right;">0.0002988</td>
<td style="text-align: right;">0</td>
</tr>
<tr>
<td style="text-align: left;">V2</td>
<td style="text-align: left;">V2</td>
<td style="text-align: left;">TRUE</td>
<td style="text-align: right;">0.0002742</td>
<td style="text-align: right;">0</td>
</tr>
<tr>
<td style="text-align: left;">V3</td>
<td style="text-align: left;">V3</td>
<td style="text-align: left;">TRUE</td>
<td style="text-align: right;">0.0002272</td>
<td style="text-align: right;">0</td>
</tr>
<tr>
<td style="text-align: left;">V4</td>
<td style="text-align: left;">V4</td>
<td style="text-align: left;">TRUE</td>
<td style="text-align: right;">0.0001224</td>
<td style="text-align: right;">0</td>
</tr>
<tr>
<td style="text-align: left;">V5</td>
<td style="text-align: left;">V5</td>
<td style="text-align: left;">TRUE</td>
<td style="text-align: right;">0.0001481</td>
<td style="text-align: right;">0</td>
</tr>
</tbody>
</table>

    plotMetrics(copykit_obj, metric = "overdispersion", label = "ground_truth")

![qc2-1](https://github.com/user-attachments/assets/e2bbd958-4dff-4980-8ee4-1dddbd585bc3)

## Example data set

First we load in the example *CopyKit* object. This data set was
generated from scDNA-seq of a human liver sample.

    tumor <- readRDS("/grid/singlecellcourse/data/tutorials/scRNA/sample_obj.rds")

Then take a look at the data structure of *CopyKit* object.

    head(tumor)

    ## class: CopyKit 
    ## dim: 6 600 
    ## metadata(3): genome resolution vst
    ## assays(6): bincounts ft ... ratios logr
    ## rownames(6): 1 2 ... 5 6
    ## rowData names(3): gc_content abspos arm
    ## colnames(600): PMTC6LiverC103DL6L7S3_S1255_L004_R1_001 PMTC6LiverC204DL1S7_S588_L002_R1_001 ...
    ##   PMTC6LiverC271AL6L7S5_S1423_L004_R1_001 PMTC6LiverC136AL6L7S3_S1288_L004_R1_001
    ## colData names(9): sample reads_assigned_bins ... reads_total percentage_duplicates
    ## reducedDimNames(0):
    ## mainExpName: NULL
    ## altExpNames(0):
    ## rowRanges has: 6 ranges
    ## Phylo: Phylogenetic tree with 0 tips and  nodes
    ## consensus dim: 0 0

    kable(rowData(tumor)[1:5,])

<table>
<thead>
<tr>
<th style="text-align: right;">gc_content</th>
<th style="text-align: right;">abspos</th>
<th style="text-align: left;">arm</th>
</tr>
</thead>
<tbody>
<tr>
<td style="text-align: right;">0.613786</td>
<td style="text-align: right;">1039596</td>
<td style="text-align: left;">p</td>
</tr>
<tr>
<td style="text-align: right;">0.591817</td>
<td style="text-align: right;">1264158</td>
<td style="text-align: left;">p</td>
</tr>
<tr>
<td style="text-align: right;">0.543128</td>
<td style="text-align: right;">1830107</td>
<td style="text-align: left;">p</td>
</tr>
<tr>
<td style="text-align: right;">0.572288</td>
<td style="text-align: right;">2065015</td>
<td style="text-align: left;">p</td>
</tr>
<tr>
<td style="text-align: right;">0.604703</td>
<td style="text-align: right;">2290536</td>
<td style="text-align: left;">p</td>
</tr>
</tbody>
</table>

    kable(colData(tumor)[1:5,])

<table>
<colgroup>
<col style="width: 18%" />
<col style="width: 18%" />
<col style="width: 9%" />
<col style="width: 6%" />
<col style="width: 7%" />
<col style="width: 8%" />
<col style="width: 7%" />
<col style="width: 7%" />
<col style="width: 5%" />
<col style="width: 10%" />
</colgroup>
<thead>
<tr>
<th style="text-align: left;"></th>
<th style="text-align: left;">sample</th>
<th style="text-align: right;">reads_assigned_bins</th>
<th style="text-align: right;">reads_unmapped</th>
<th style="text-align: right;">reads_duplicates</th>
<th style="text-align: right;">reads_multimapped</th>
<th style="text-align: right;">reads_unassigned</th>
<th style="text-align: right;">reads_ambiguous</th>
<th style="text-align: right;">reads_total</th>
<th style="text-align: right;">percentage_duplicates</th>
</tr>
</thead>
<tbody>
<tr>
<td
style="text-align: left;">PMTC6LiverC103DL6L7S3_S1255_L004_R1_001</td>
<td
style="text-align: left;">PMTC6LiverC103DL6L7S3_S1255_L004_R1_001</td>
<td style="text-align: right;">506994</td>
<td style="text-align: right;">27749</td>
<td style="text-align: right;">67923</td>
<td style="text-align: right;">0</td>
<td style="text-align: right;">105388</td>
<td style="text-align: right;">115</td>
<td style="text-align: right;">708169</td>
<td style="text-align: right;">0.096</td>
</tr>
<tr>
<td style="text-align: left;">PMTC6LiverC204DL1S7_S588_L002_R1_001</td>
<td style="text-align: left;">PMTC6LiverC204DL1S7_S588_L002_R1_001</td>
<td style="text-align: right;">476881</td>
<td style="text-align: right;">36334</td>
<td style="text-align: right;">45716</td>
<td style="text-align: right;">0</td>
<td style="text-align: right;">98424</td>
<td style="text-align: right;">96</td>
<td style="text-align: right;">657451</td>
<td style="text-align: right;">0.070</td>
</tr>
<tr>
<td style="text-align: left;">PMTC6LiverC258AL1S3_S258_L001_R1_001</td>
<td style="text-align: left;">PMTC6LiverC258AL1S3_S258_L001_R1_001</td>
<td style="text-align: right;">549322</td>
<td style="text-align: right;">27843</td>
<td style="text-align: right;">50278</td>
<td style="text-align: right;">0</td>
<td style="text-align: right;">111227</td>
<td style="text-align: right;">107</td>
<td style="text-align: right;">738777</td>
<td style="text-align: right;">0.068</td>
</tr>
<tr>
<td style="text-align: left;">PMTC6LiverC154AL1S2_S154_L001_R1_001</td>
<td style="text-align: left;">PMTC6LiverC154AL1S2_S154_L001_R1_001</td>
<td style="text-align: right;">812987</td>
<td style="text-align: right;">36743</td>
<td style="text-align: right;">78314</td>
<td style="text-align: right;">0</td>
<td style="text-align: right;">155468</td>
<td style="text-align: right;">179</td>
<td style="text-align: right;">1083691</td>
<td style="text-align: right;">0.072</td>
</tr>
<tr>
<td
style="text-align: left;">PMTC6LiverC247AL4L5S3_S1015_L003_R1_001</td>
<td
style="text-align: left;">PMTC6LiverC247AL4L5S3_S1015_L003_R1_001</td>
<td style="text-align: right;">624401</td>
<td style="text-align: right;">35599</td>
<td style="text-align: right;">74604</td>
<td style="text-align: right;">0</td>
<td style="text-align: right;">131717</td>
<td style="text-align: right;">111</td>
<td style="text-align: right;">866432</td>
<td style="text-align: right;">0.086</td>
</tr>
</tbody>
</table>

    kable(segment_ratios(tumor)[1:5,1:5])

<table>
<colgroup>
<col style="width: 20%" />
<col style="width: 19%" />
<col style="width: 19%" />
<col style="width: 19%" />
<col style="width: 20%" />
</colgroup>
<thead>
<tr>
<th
style="text-align: right;">PMTC6LiverC103DL6L7S3_S1255_L004_R1_001</th>
<th style="text-align: right;">PMTC6LiverC204DL1S7_S588_L002_R1_001</th>
<th style="text-align: right;">PMTC6LiverC258AL1S3_S258_L001_R1_001</th>
<th style="text-align: right;">PMTC6LiverC154AL1S2_S154_L001_R1_001</th>
<th
style="text-align: right;">PMTC6LiverC247AL4L5S3_S1015_L003_R1_001</th>
</tr>
</thead>
<tbody>
<tr>
<td style="text-align: right;">1</td>
<td style="text-align: right;">1</td>
<td style="text-align: right;">0.98</td>
<td style="text-align: right;">0.71</td>
<td style="text-align: right;">1</td>
</tr>
<tr>
<td style="text-align: right;">1</td>
<td style="text-align: right;">1</td>
<td style="text-align: right;">0.98</td>
<td style="text-align: right;">0.71</td>
<td style="text-align: right;">1</td>
</tr>
<tr>
<td style="text-align: right;">1</td>
<td style="text-align: right;">1</td>
<td style="text-align: right;">0.98</td>
<td style="text-align: right;">0.71</td>
<td style="text-align: right;">1</td>
</tr>
<tr>
<td style="text-align: right;">1</td>
<td style="text-align: right;">1</td>
<td style="text-align: right;">0.98</td>
<td style="text-align: right;">0.71</td>
<td style="text-align: right;">1</td>
</tr>
<tr>
<td style="text-align: right;">1</td>
<td style="text-align: right;">1</td>
<td style="text-align: right;">0.98</td>
<td style="text-align: right;">0.71</td>
<td style="text-align: right;">1</td>
</tr>
</tbody>
</table>

## Quality Control

First we want to detect euploid cells by calculating the sample-wise
coefficient of variation from the segment ratio means. The threshold can
be changed from the automatic detection to a custom threshold with the
argument `resolution`. By setting a threshold = 0.1,
`findAneuploidCells()` will mark as euploid all cells with a coefficient
of variation less or equal than 0.1.

    tumor <- findAneuploidCells(tumor, seed = 17)

    ## number of iterations= 15

    ## Copykit detected 244 that are possibly diploid cells using a resolution of: 0.067

    ## Added information to colData(CopyKit).

Then we detect low-quality samples by a k-nearest-neighbors filtering
(default k=5). Cells in which the correlation value is lower than the
defined threshold are classified as low-quality cells (default
resolution=0.9).

    tumor <- findOutliers(tumor, k = 5, resolution = 0.9)

    ## Calculating correlation matrix.

    ## Marked 70 cells as outliers.

    ## Adding information to metadata. Access with colData(scCNA).

    ## Done.

    kable(colData(tumor)[1:5,])

<table>
<colgroup>
<col style="width: 14%" />
<col style="width: 14%" />
<col style="width: 7%" />
<col style="width: 5%" />
<col style="width: 6%" />
<col style="width: 6%" />
<col style="width: 6%" />
<col style="width: 5%" />
<col style="width: 4%" />
<col style="width: 8%" />
<col style="width: 4%" />
<col style="width: 5%" />
<col style="width: 5%" />
<col style="width: 2%" />
</colgroup>
<thead>
<tr>
<th style="text-align: left;"></th>
<th style="text-align: left;">sample</th>
<th style="text-align: right;">reads_assigned_bins</th>
<th style="text-align: right;">reads_unmapped</th>
<th style="text-align: right;">reads_duplicates</th>
<th style="text-align: right;">reads_multimapped</th>
<th style="text-align: right;">reads_unassigned</th>
<th style="text-align: right;">reads_ambiguous</th>
<th style="text-align: right;">reads_total</th>
<th style="text-align: right;">percentage_duplicates</th>
<th style="text-align: left;">is_aneuploid</th>
<th style="text-align: right;">find_normal_cv</th>
<th style="text-align: right;">cell_corr_value</th>
<th style="text-align: left;">outlier</th>
</tr>
</thead>
<tbody>
<tr>
<td
style="text-align: left;">PMTC6LiverC103DL6L7S3_S1255_L004_R1_001</td>
<td
style="text-align: left;">PMTC6LiverC103DL6L7S3_S1255_L004_R1_001</td>
<td style="text-align: right;">506994</td>
<td style="text-align: right;">27749</td>
<td style="text-align: right;">67923</td>
<td style="text-align: right;">0</td>
<td style="text-align: right;">105388</td>
<td style="text-align: right;">115</td>
<td style="text-align: right;">708169</td>
<td style="text-align: right;">0.096</td>
<td style="text-align: left;">FALSE</td>
<td style="text-align: right;">0.02</td>
<td style="text-align: right;">1.000</td>
<td style="text-align: left;">FALSE</td>
</tr>
<tr>
<td style="text-align: left;">PMTC6LiverC204DL1S7_S588_L002_R1_001</td>
<td style="text-align: left;">PMTC6LiverC204DL1S7_S588_L002_R1_001</td>
<td style="text-align: right;">476881</td>
<td style="text-align: right;">36334</td>
<td style="text-align: right;">45716</td>
<td style="text-align: right;">0</td>
<td style="text-align: right;">98424</td>
<td style="text-align: right;">96</td>
<td style="text-align: right;">657451</td>
<td style="text-align: right;">0.070</td>
<td style="text-align: left;">FALSE</td>
<td style="text-align: right;">0.00</td>
<td style="text-align: right;">1.000</td>
<td style="text-align: left;">FALSE</td>
</tr>
<tr>
<td style="text-align: left;">PMTC6LiverC258AL1S3_S258_L001_R1_001</td>
<td style="text-align: left;">PMTC6LiverC258AL1S3_S258_L001_R1_001</td>
<td style="text-align: right;">549322</td>
<td style="text-align: right;">27843</td>
<td style="text-align: right;">50278</td>
<td style="text-align: right;">0</td>
<td style="text-align: right;">111227</td>
<td style="text-align: right;">107</td>
<td style="text-align: right;">738777</td>
<td style="text-align: right;">0.068</td>
<td style="text-align: left;">FALSE</td>
<td style="text-align: right;">0.06</td>
<td style="text-align: right;">0.678</td>
<td style="text-align: left;">TRUE</td>
</tr>
<tr>
<td style="text-align: left;">PMTC6LiverC154AL1S2_S154_L001_R1_001</td>
<td style="text-align: left;">PMTC6LiverC154AL1S2_S154_L001_R1_001</td>
<td style="text-align: right;">812987</td>
<td style="text-align: right;">36743</td>
<td style="text-align: right;">78314</td>
<td style="text-align: right;">0</td>
<td style="text-align: right;">155468</td>
<td style="text-align: right;">179</td>
<td style="text-align: right;">1083691</td>
<td style="text-align: right;">0.072</td>
<td style="text-align: left;">TRUE</td>
<td style="text-align: right;">0.54</td>
<td style="text-align: right;">0.972</td>
<td style="text-align: left;">FALSE</td>
</tr>
<tr>
<td
style="text-align: left;">PMTC6LiverC247AL4L5S3_S1015_L003_R1_001</td>
<td
style="text-align: left;">PMTC6LiverC247AL4L5S3_S1015_L003_R1_001</td>
<td style="text-align: right;">624401</td>
<td style="text-align: right;">35599</td>
<td style="text-align: right;">74604</td>
<td style="text-align: right;">0</td>
<td style="text-align: right;">131717</td>
<td style="text-align: right;">111</td>
<td style="text-align: right;">866432</td>
<td style="text-align: right;">0.086</td>
<td style="text-align: left;">FALSE</td>
<td style="text-align: right;">0.00</td>
<td style="text-align: right;">1.000</td>
<td style="text-align: left;">FALSE</td>
</tr>
</tbody>
</table>

Visualize the QC results by a heatmap.

    plotHeatmap(tumor, 
                order_cells = "hclust",
                label = c('is_aneuploid','outlier'),
                row_split = 'outlier', 
                n_threads = n_threads)

![qcht-1](https://github.com/user-attachments/assets/1896d84f-8565-4ef7-9661-a4094715ba04)

In the next step of the QC we remove unwanted cells by sub-setting the
*CopyKit* object.

    tumor <- tumor[,colData(tumor)$is_aneuploid == TRUE]
    tumor <- tumor[,colData(tumor)$outlier == FALSE]

We can check the data quality again after running QC.

    tumor <- runMetrics(tumor)

    ## Calculating overdispersion.

    ## Counting breakpoints.

    ## Done.

    plotMetrics(tumor, metric = c("reads_total", "percentage_duplicates","overdispersion","breakpoint_count"))

![metric-1](https://github.com/user-attachments/assets/143ac04c-622e-4d30-83be-fed15c823c41)

***Optional*** For data with low read counts, to improve copy number
calling, we adopt a data smoothing method called “KNN smoothing” by
borrowing information from cells’ nearest neighbors.

    tumor <-knnSmooth(tumor, k = 4)

The dataset should now be ready to proceed with the analysis.

## Clustering

We apply dimension reduction and embed the data into 2 dimensional
space.

    tumor <- runUmap(tumor, seed = 17)
    kable(reducedDim(tumor)[1:5,])

<table>
<tbody>
<tr>
<td style="text-align: left;">PMTC6LiverC154AL1S2_S154_L001_R1_001</td>
<td style="text-align: right;">-1.305304</td>
<td style="text-align: right;">-1.7615004</td>
</tr>
<tr>
<td style="text-align: left;">PMTC6LiverC72AL3S1_S840_L003_R1_001</td>
<td style="text-align: right;">-2.689617</td>
<td style="text-align: right;">-0.7739594</td>
</tr>
<tr>
<td style="text-align: left;">PMTC6LiverC223AL1S3_S223_L001_R1_001</td>
<td style="text-align: right;">-0.449062</td>
<td style="text-align: right;">1.0514750</td>
</tr>
<tr>
<td style="text-align: left;">PMTC6LiverC153AL1S6_S537_L002_R1_001</td>
<td style="text-align: right;">-2.841246</td>
<td style="text-align: right;">-1.4517851</td>
</tr>
<tr>
<td style="text-align: left;">PMTC6LiverC198DL1S7_S582_L002_R1_001</td>
<td style="text-align: right;">-2.180039</td>
<td style="text-align: right;">0.1043927</td>
</tr>
</tbody>
</table>

    plotUmap(tumor)

![umap-1](https://github.com/user-attachments/assets/8a7d1950-ec58-4468-9ab5-8db1491c6fa2)

By default, *CopyKit* uses
[hdbscan](https://hdbscan.readthedocs.io/en/latest/how_hdbscan_works.html)
as clustering method and it is recommended to do so. To perform
clustering, `k` should be pre-determined To help with choosing `k`,
*CopyKit* provides the helper function `findSuggestedK()` to bootstrap
clustering over a range of k values, and returns the value that
maximizes the jaccard similarity.

    tumor <- findSuggestedK(tumor, k_range = 2:6)

    ## Calculating jaccard similarity for k range: 2 3 4 5 6

    ## 

    ## Suggested k = 6 with median jaccard similarity of: 0.966

    plotSuggestedK(tumor)

![findk-1](https://github.com/user-attachments/assets/7b308287-2cfa-4ceb-842e-3bcd3d1393d3)

    plotSuggestedK(tumor, geom = 'tile')

![findk-2](https://github.com/user-attachments/assets/58f3aec5-913f-483f-b226-3e5555a309b2)

Finally we cluster the cells using hdbscan with preferred k.

    tumor <- findClusters(tumor)

    ## Using suggested k_subclones = 6

    ## Finding clusters, using method: hdbscan

    ## Found 4 subclones.

    ## Done.

Check the clustering result.

    tumor <- calcConsensus(tumor);tumor <- runConsensusPhylo(tumor)

    plotUmap(tumor,  label = 'subclones')

![visual-1](https://github.com/user-attachments/assets/34bf28f8-4965-41a5-b671-8e51d3321afa)

    plotHeatmap(tumor, 
                order_cells = "hclust",
                row_split = "subclones",
                label = 'subclones', 
                n_threads = n_threads)

![visual-2](https://github.com/user-attachments/assets/6764b95d-10ab-487b-9b41-635b1c654a50)

It is possible that a subgroup of [clustering
outliers](https://hdbscan.readthedocs.io/en/latest/outlier_detection.html)
is identified. Outliers are added to subgroup c0 and should be removed.

    tumor_c0 <- tumor[,colData(tumor)$subclones == 'c0']
    tumor <- tumor[,colData(tumor)$subclones != 'c0']
    colData(tumor)$subclones <- droplevels(colData(tumor)$subclones)

Excluded data can be easily merged back. This can also be used to merge
2 *CopyKit* objects.

    merged <- cbind(tumor, tumor_c0)

## Ploidy and Integer estimation

*CopyKit* supports different methods of calculating integer copy number
profiles.

1.  Computational ploidies:
    [scquantum](https://github.com/navinlabcode/scquantum) is a method
    that estimates ploidy, and uses the ploidy estimate to scale the
    data to absolute copy numbers given bincount data from single-cell
    copy number profiling.

<!-- -->

    tumor <- calcInteger(tumor, 
                         method = 'scquantum', 
                         assay = 'bincounts')

1.  Fixed: a fixed value of ploidy (generally determined using Flow
    Cytometry) will be used to scale all cells.

<!-- -->

    tumor <- calcInteger(tumor, 
                         method = 'fixed', 
                         ploidy_value = 4.3)

Plot the integer copy number heatmap

    plotHeatmap(tumor, 
                assay = 'integer',
                order_cells = "hclust",
                row_split = "subclones",
                label = 'subclones', 
                n_threads = n_threads)

![visualint-1](https://github.com/user-attachments/assets/17dd29ca-4e0f-4793-999f-52fc135292d1)

We can also check profile of any cell using the `plotRatio()`. Here shown
profile of a cell from c1.

    plotRatio(tumor, sample_name = 'PMTC6LiverC281AL6L7S5_S1433_L004_R1_001')

![ratio-1](https://github.com/user-attachments/assets/4b7d3092-1136-45fe-9001-363e1444722a)

## Phylogeny

To run a phylogenetic analysis of cells’ copy number profiles, use the
function `runPhylo()`. Available methods are [Neighbor
Joining](https://pubmed.ncbi.nlm.nih.gov/3447015/) and [Balanced Minimum
evolution](https://pubmed.ncbi.nlm.nih.gov/8412650/). Trees can also be
visualized by `plotPhylo()`

    tumor <- runPhylo(tumor,
                      assay = 'segment_ratios',
                      metric = 'manhattan',
                      n_threads = n_threads)
    phylo(tumor)

    ## 
    ## Phylogenetic tree with 313 tips and 312 internal nodes.
    ## 
    ## Tip labels:
    ##   PMTC6LiverC154AL1S2_S154_L001_R1_001, PMTC6LiverC72AL3S1_S840_L003_R1_001, PMTC6LiverC223AL1S3_S223_L001_R1_001, PMTC6LiverC153AL1S6_S537_L002_R1_001, PMTC6LiverC198DL1S7_S582_L002_R1_001, PMTC6LiverC161AL4L5S1_S929_L003_R1_001, ...
    ## 
    ## Rooted; includes branch length(s).

    plotPhylo(tumor, label = 'subclones')

![phylo-1](https://github.com/user-attachments/assets/166ca98f-1142-47a7-ac22-22b7ba5e642c)

Single cell phylogeny is very prone to data noise. By taking the median of all
cells from the same subclone, we can build subclonal consensus profiles
and construct phylogeny from there. We can also root the consensus tree
by a diploid profile.

    tumor <- calcConsensus(tumor, assay = 'segment_ratios')
    kable(consensus(tumor)[1:5,])

<table>
<thead>
<tr>
<th style="text-align: left;"></th>
<th style="text-align: right;">c1</th>
<th style="text-align: right;">c2</th>
<th style="text-align: right;">c3</th>
<th style="text-align: right;">c4</th>
</tr>
</thead>
<tbody>
<tr>
<td style="text-align: left;">V1</td>
<td style="text-align: right;">0.69</td>
<td style="text-align: right;">0.73</td>
<td style="text-align: right;">0.68</td>
<td style="text-align: right;">0.69</td>
</tr>
<tr>
<td style="text-align: left;">V2</td>
<td style="text-align: right;">0.69</td>
<td style="text-align: right;">0.73</td>
<td style="text-align: right;">0.68</td>
<td style="text-align: right;">0.69</td>
</tr>
<tr>
<td style="text-align: left;">V3</td>
<td style="text-align: right;">0.69</td>
<td style="text-align: right;">0.73</td>
<td style="text-align: right;">0.68</td>
<td style="text-align: right;">0.69</td>
</tr>
<tr>
<td style="text-align: left;">V4</td>
<td style="text-align: right;">0.69</td>
<td style="text-align: right;">0.73</td>
<td style="text-align: right;">0.68</td>
<td style="text-align: right;">0.69</td>
</tr>
<tr>
<td style="text-align: left;">V5</td>
<td style="text-align: right;">0.69</td>
<td style="text-align: right;">0.73</td>
<td style="text-align: right;">0.68</td>
<td style="text-align: right;">0.69</td>
</tr>
</tbody>
</table>

    tumor <- runConsensusPhylo(tumor, root = 'neutral')
    consensusPhylo(tumor)

    ## 
    ## Phylogenetic tree with 4 tips and 3 internal nodes.
    ## 
    ## Tip labels:
    ##   c1, c2, c3, c4
    ## 
    ## Rooted; includes branch length(s).

    plotPhylo(tumor, label = 'subclones', consensus = TRUE)

![consensus-1](https://github.com/user-attachments/assets/25bca430-e317-4105-84ed-7cf36e52e6c4)

To further understand the what copy number events contribute to the
lineage, we can also plot consensus heatmaps annotated by oncogenes.

    genes = c("CDKN2A",
              "FGFR1",
              "TP53",
              "PTEN",
              "MYC",
              "CDKN1A",
              "MDM2",
              "AURKA",
              "PIK3CA",
              "CCND1",
              "KRAS")

    tumor <- calcConsensus(tumor, assay = 'integer')
    plotHeatmap(tumor, 
                consensus = TRUE,
                label = 'subclones',
                genes = genes,
                n_threads = n_threads)

![consensuspl-1](https://github.com/user-attachments/assets/420b1c74-7567-42a8-9a2f-856a3f188513)

Or more intuitively, check copy number states across of genes in
different subclones.

    plotGeneCopy(tumor, 
                 genes = genes,
                 label = 'subclones',
                 dodge.width = 0.8)

![consensusgene-1](https://github.com/user-attachments/assets/a0962735-8ca0-4645-ba97-f7cbb89a8ee8)

Also note that all the plot functions except heatmap are based on
`ggplot2`, thus we can further customize them by adding themes, etc..

    plotGeneCopy(tumor, 
                 genes = genes,
                 label = 'subclones',
                 dodge.width = 0.8) +
      ggplot2::ylim(c(0,4)) +
      ggplot2::ggtitle("Copy number status across genes") +
      ggplot2::theme_linedraw()

![custplot-1](https://github.com/user-attachments/assets/616dde5f-2186-4871-a4e2-f8cae312126a)

## Session info

    sessionInfo()

    ## R version 4.4.1 (2024-06-14)
    ## Platform: x86_64-pc-linux-gnu
    ## Running under: Rocky Linux 8.10 (Green Obsidian)
    ## 
    ## Matrix products: default
    ## BLAS/LAPACK: FlexiBLAS OPENBLAS;  LAPACK version 3.10.1
    ## 
    ## locale:
    ##  [1] LC_CTYPE=en_US.UTF-8       LC_NUMERIC=C               LC_TIME=en_US.UTF-8        LC_COLLATE=en_US.UTF-8    
    ##  [5] LC_MONETARY=en_US.UTF-8    LC_MESSAGES=en_US.UTF-8    LC_PAPER=en_US.UTF-8       LC_NAME=C                 
    ##  [9] LC_ADDRESS=C               LC_TELEPHONE=C             LC_MEASUREMENT=en_US.UTF-8 LC_IDENTIFICATION=C       
    ## 
    ## time zone: America/New_York
    ## tzcode source: system (glibc)
    ## 
    ## attached base packages:
    ## [1] stats4    stats     graphics  grDevices utils     datasets  methods   base     
    ## 
    ## other attached packages:
    ##  [1] BiocParallel_1.40.2         copykit_0.1.3               DNAcopy_1.76.0              Rsubread_2.16.1            
    ##  [5] SingleCellExperiment_1.24.0 SummarizedExperiment_1.36.0 Biobase_2.66.0              GenomicRanges_1.58.0       
    ##  [9] GenomeInfoDb_1.42.3         IRanges_2.40.1              S4Vectors_0.44.0            BiocGenerics_0.52.0        
    ## [13] MatrixGenerics_1.18.1       matrixStats_1.5.0           knitr_1.50                 
    ## 
    ## loaded via a namespace (and not attached):
    ##   [1] RColorBrewer_1.1-3      rstudioapi_0.17.1       jsonlite_2.0.0          shape_1.4.6.1          
    ##   [5] magrittr_2.0.3          magick_2.8.7            modeltools_0.2-24       ggbeeswarm_0.7.2       
    ##   [9] farver_2.1.2            rmarkdown_2.29          GlobalOptions_0.1.2     fs_1.6.6               
    ##  [13] zlibbioc_1.52.0         vctrs_0.6.5             memoise_2.0.1           Cairo_1.6-2            
    ##  [17] ggtree_3.10.1           htmltools_0.5.8.1       S4Arrays_1.6.0          forcats_1.0.0          
    ##  [21] BiocNeighbors_2.0.1     SparseArray_1.6.2       gridGraphics_0.5-1      sass_0.4.10            
    ##  [25] bslib_0.9.0             htmlwidgets_1.6.4       cachem_1.1.0            plotly_4.10.4          
    ##  [29] igraph_2.1.4            mime_0.13               lifecycle_1.0.4         iterators_1.0.14       
    ##  [33] pkgconfig_2.0.3         Matrix_1.7-3            R6_2.6.1                fastmap_1.2.0          
    ##  [37] GenomeInfoDbData_1.2.13 shiny_1.11.0            clue_0.3-66             digest_0.6.37          
    ##  [41] aplot_0.2.7             colorspace_2.1-1        ggnewscale_0.5.2        patchwork_1.3.0        
    ##  [45] irlba_2.3.5.1           labeling_0.4.3          httr_1.4.7              abind_1.4-8            
    ##  [49] compiler_4.4.1          withr_3.0.2             doParallel_1.0.17       viridis_0.6.5          
    ##  [53] MASS_7.3-65             DelayedArray_0.32.0     rjson_0.2.23            bluster_1.12.0         
    ##  [57] gtools_3.9.5            tools_4.4.1             vipor_0.4.7             beeswarm_0.4.0         
    ##  [61] ape_5.8-1               prabclus_2.3-4          httpuv_1.6.16           nnet_7.3-20            
    ##  [65] glue_1.8.0              dbscan_1.2.2            nlme_3.1-168            promises_1.3.3         
    ##  [69] grid_4.4.1              cluster_2.1.8.1         generics_0.1.4          gtable_0.3.6           
    ##  [73] rmdformats_1.0.4        class_7.3-23            tidyr_1.3.1             data.table_1.17.6      
    ##  [77] XVector_0.46.0          flexmix_2.3-20          foreach_1.5.2           pillar_1.10.2          
    ##  [81] yulab.utils_0.2.0       later_1.4.2             robustbase_0.99-4-1     circlize_0.4.16        
    ##  [85] splines_4.4.1           dplyr_1.1.4             treeio_1.26.0           lattice_0.22-7         
    ##  [89] FNN_1.1.4.1             survival_3.8-3          tidyselect_1.2.1        ComplexHeatmap_2.18.0  
    ##  [93] miniUI_0.1.2            amap_0.8-20             gridExtra_2.3           bookdown_0.43          
    ##  [97] xfun_0.52               mixtools_2.0.0.1        diptest_0.77-1          scquantum_1.0.0        
    ## [101] DEoptimR_1.1-3-1        UCSC.utils_1.2.0        lazyeval_0.2.2          ggfun_0.1.9            
    ## [105] yaml_2.3.10             evaluate_1.0.4          codetools_0.2-20        kernlab_0.9-33         
    ## [109] tibble_3.3.0            ggplotify_0.1.2         cli_3.6.5               uwot_0.2.3             
    ## [113] xtable_1.8-4            jquerylib_0.1.4         segmented_2.1-4         dichromat_2.0-0.1      
    ## [117] Rcpp_1.0.14             png_0.1-8               fastcluster_1.3.0       parallel_4.4.1         
    ## [121] ggplot2_3.5.2           mclust_6.1.1            ggalluvial_0.12.5       viridisLite_0.4.2      
    ## [125] tidytree_0.4.6          scales_1.4.0            purrr_1.0.4             crayon_1.5.3           
    ## [129] fpc_2.2-13              GetoptLong_1.0.5        rlang_1.1.6
