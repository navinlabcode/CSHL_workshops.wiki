# Data to be used in each workshop is listed below for download. 

Note that paths will depend on your system, so initial data loading code blocks in each workshop need to be modified.

## 1. scRNA: Processing Basics Data download
Downloadable data set (GSM7500435_hbca_c126_filtered_feature_bc_matrix.h5) from [google drive here.](https://drive.google.com/file/d/1ffmTbt3qrQ54yks7UtWd0jWQqqGtrCVo/view?usp=drive_link)


## 2. scDNA: CopyKit

Downloadable data set (sample_obj.rds) from [dropbox here.](https://www.dropbox.com/scl/fo/zevk1241bwzazxmdvldx8/AAQCNjaRIdIm_UZTxzcCrGw/scdna/sample_obj.rds?rlkey=kmx607yvthl17l02dsdcnpzck&st=3a5sxcpo&dl=0)


## 3. scRNA Copy Number Inference

Downloadable data set (input_seu.rds) from [dropbox here.](https://www.dropbox.com/scl/fi/ctqp1o6wf3wz1ttso5tk9/input_seu.rds?rlkey=11ilau8hasvrrwstaf0o1z3vj&st=3e4ebias&dl=0)


## 4. scRNA Integration
folders BCHBCA81R_10xfix and BCMHBCA81R_intron can both be downloaded from [dropbox here.](https://www.dropbox.com/scl/fo/6ebc2334fkc3j1lqmr7jy/ABk2TAqlZtlZOY02Vyze9BM?rlkey=ruhzzd4xkdnuxqnttwj31nixp&e=1&st=2q8owiik&dl=0
)

Make sure to unzip the dropbox download before starting.

## 5. Spatial RNA Visium HD
In this tutorial, we will use one of 10X public datasets, [Human Breast Cancer (Fresh Frozen)](https://www.10xgenomics.com/datasets/visium-hd-cytassist-gene-expression-libraries-human-breast-cancer-ff-ultima).

More different tissue type data can be found at [here](https://www.10xgenomics.com/datasets?configure%5BhitsPerPage%5D=50&configure%5BmaxValuesPerFacet%5D=1000&query=HD)

To download in bash (terminal environment).

### Human breast version of workshop
```bash
# standard spaceranger output for visiumHD
# human breast
curl -O https://cf.10xgenomics.com/samples/spatial-exp/3.1.2/Visium_HD_FF_Human_Breast_Cancer/Visium_HD_FF_Human_Breast_Cancer_web_summary.html
curl -O https://cf.10xgenomics.com/samples/spatial-exp/3.1.2/Visium_HD_FF_Human_Breast_Cancer/Visium_HD_FF_Human_Breast_Cancer_cloupe_008um.cloupe
curl -O https://cf.10xgenomics.com/samples/spatial-exp/3.1.2/Visium_HD_FF_Human_Breast_Cancer/Visium_HD_FF_Human_Breast_Cancer_feature_slice.h5
curl -O https://cf.10xgenomics.com/samples/spatial-exp/3.1.2/Visium_HD_FF_Human_Breast_Cancer/Visium_HD_FF_Human_Breast_Cancer_metrics_summary.csv
curl -O https://cf.10xgenomics.com/samples/spatial-exp/3.1.2/Visium_HD_FF_Human_Breast_Cancer/Visium_HD_FF_Human_Breast_Cancer_molecule_info.h5
curl -O https://cf.10xgenomics.com/samples/spatial-exp/3.1.2/Visium_HD_FF_Human_Breast_Cancer/Visium_HD_FF_Human_Breast_Cancer_spatial.tar.gz
curl -O https://s3-us-west-2.amazonaws.com/10x.files/samples/spatial-exp/3.1.2/Visium_HD_FF_Human_Breast_Cancer/Visium_HD_FF_Human_Breast_Cancer_binned_outputs.tar.gz
## unzip
tar -xvf Visium_HD_FF_Human_Breast_Cancer_spatial.tar.gz
tar -xvf Visium_HD_FF_Human_Breast_Cancer_binned_outputs.tar.gz
```

and unzip
```bash
tar -xvf Visium_HD_FF_Human_Breast_Cancer_spatial.tar.gz
tar -xvf Visium_HD_FF_Human_Breast_Cancer_binned_outputs.tar.gz
```

### Mouse brain version

```bash
# standard spaceranger output for visiumHD
curl -O https://cf.10xgenomics.com/samples/spatial-exp/3.0.0/Visium_HD_Mouse_Brain/Visium_HD_Mouse_Brain_web_summary.html
curl -O https://cf.10xgenomics.com/samples/spatial-exp/3.0.0/Visium_HD_Mouse_Brain/Visium_HD_Mouse_Brain_cloupe_008um.cloupe
curl -O https://cf.10xgenomics.com/samples/spatial-exp/3.0.0/Visium_HD_Mouse_Brain/Visium_HD_Mouse_Brain_feature_slice.h5
curl -O https://cf.10xgenomics.com/samples/spatial-exp/3.0.0/Visium_HD_Mouse_Brain/Visium_HD_Mouse_Brain_metrics_summary.csv
curl -O https://cf.10xgenomics.com/samples/spatial-exp/3.0.0/Visium_HD_Mouse_Brain/Visium_HD_Mouse_Brain_molecule_info.h5
curl -O https://cf.10xgenomics.com/samples/spatial-exp/3.0.0/Visium_HD_Mouse_Brain/Visium_HD_Mouse_Brain_spatial.tar.gz
curl -O https://cf.10xgenomics.com/samples/spatial-exp/3.0.0/Visium_HD_Mouse_Brain/Visium_HD_Mouse_Brain_binned_outputs.tar.gz
```

```bash
tar -xvf Visium_HD_Mouse_Brain_spatial.tar.gz
tar -xvf Visium_HD_Mouse_Brain_binned_outputs.tar.gz
```

## 6. Xenium (5k) in situ
The file is [located here.](https://www.10xgenomics.com/datasets/xenium-prime-ffpe-human-breast-cancer)

Note that this file is large (40GB) so unlikely to run well on a local setup. An HPC is most likely required.

```bash
# Download (~40 GB)
wget -c --progress=bar \
  -P RawData \
  https://s3-us-west-2.amazonaws.com/10x.files/samples/xenium/3.0.0/Xenium_Prime_Breast_Cancer_FFPE/Xenium_Prime_Breast_Cancer_FFPE_outs.zip

# Unzip
unzip RawData/Xenium_Prime_Breast_Cancer_FFPE_outs.zip \
  -d RawData/Xenium_Prime_outs/
```

The RDS files used in this Xenium session are available for online participants through the following link:

[Download the RDS files from Dropbox](https://www.dropbox.com/scl/fo/skrujyu0hxhmyh5i8g5aa/ACAJL0_YdeOozmHtIalevpg?rlkey=ot7brma76k9tuorygycoyeibh&st=ndif3ubz&dl=0)
