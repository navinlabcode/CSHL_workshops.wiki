## =========================
## 1. Basic data handling
## =========================
library(Matrix)
library(matrixStats)
library(tidyverse)
library(dplyr)
library(reshape2)
library(arrow)
library(schard)
library(BiocParallel)
library(Rfast)
library(Rfast2)
library(BiocNeighbors)



## =========================
## 2. Plotting and visualization
## =========================
library(ggplot2)
library(grid)
library(cowplot)
library(patchwork)
library(plotly)
library(ggpubr)
library(ggrepel)
library(RColorBrewer)
library(paletteer)
library(fields)
library(ComplexHeatmap)

## =========================
## 3. scRNA-seq analysis
## =========================
library(Seurat)    ## 5.4.0
library(SeuratWrappers)
library(SeuratData)
library(SeuratExtend)
library(presto)
library(scCustomize)

## =========================
## 4. Spatial transcriptomics
## =========================
library(Banksy)
library(Giotto)
library(spacexr)
library(spdep)
library(terra)
library(deldir)
library(FNN)

## =========================
## 5. CNV inference
## =========================
library(copykat)
library(copykit)
library(infercnv)
library(SpatialInferCNV)

## =========================
## 6. Integration / batch correction
## =========================
library(harmony)
library(batchelor)

## =========================
## 7. Reference annotation
## =========================
library(SingleR)  
library(celldex)
library(scRNAseq)
library(Azimuth)
library(AzimuthAPI)

library(msigdbr)
library(fgsea)
library(scrapper)