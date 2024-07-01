# Use code in **2.1 Spatial RNA: Visium** to analysis Brain data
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
# Path to the downsampled smaller dataset
Brain_subset_Path <- "/Users/admin/Desktop/CSHL_2024/Curio_Brain_downsample/Brain_subset.rds"
Brain_SC_Path <- "/Users/admin/Desktop/CSHL_2024/Curio_Brain_downsample/your_working_folder/MouseBrain_snRNA_V4_obj.rds"
Processed_filtered_Brain_Path <-"/Users/admin/Desktop/CSHL_2024/Curio_Brain_downsample/your_working_folder/Processed_filtered_Brain.rds"
```

# Load data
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
```

```R
```

```R
```

```R
```

```R
```
```R
```
```R
```
```R
```

```R
```

```R
```

```R
```

```R
```
