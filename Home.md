<img src="https://www.cshl.edu/wp-content/uploads/2018/07/CSHL-Standard-display.png">

# Welcome to the 2024 Cold Spring Harbor Single Cell Course wiki! (Navin lab parts).

We'll be covering most of the single-cell RNA seq and spatial transcriptomics parts of the course.
Here are the list of workshops:


| Workshop | Instructors |
| :--- | :--- |
| [1.1 scRNA: Processing Basics](https://github.com/navinlabcode/CSHL_workshops/wiki/1.1-scRNA:-Processing-Basics) | Yiyun Lin, Anna Casasent, and Chenling Tang |
| [1.2 scRNA: Copy Number Inference](https://github.com/navinlabcode/CSHL_workshops/wiki/1.2-scRNA:-Copy-Number-Inference)| Yiyun Lin |
| [1.3 scRNA: Integration](https://github.com/navinlabcode/CSHL_workshops/wiki/1.3-scRNA:-Integration)| Ryan Mulqueen and Yiyun Lin |
| [2.1 Spatial RNA: Visium](https://github.com/navinlabcode/CSHL_workshops/wiki/2.1-Spatial-RNA:-Visium) | Ping Xu and Aatish Thennavan |
| [2.2 Spatial RNA: Curio Seeker](https://github.com/navinlabcode/CSHL_workshops/wiki/2.2-Spatial-RNA:-Curio-Seeker) | Ping Xu and Aatish Thennavan |
| [3.1 scDNA: CopyKit](https://github.com/navinlabcode/CSHL_workshops/wiki/3.1-scDNA:-CopyKit) | Kris Wang |

| Lecture | Instructors |
| :--- | :--- |
| [Single Cell Genomics Overview](https://www.dropbox.com/scl/fi/nqqgf1rpkopuqpwyqz0rb/CSHL_sIngle_cell_genomics_overview_NAVIN_2024.pdf?rlkey=1h4pjyvuewm74yujhizi1sbdo&dl=0) | Nick Navin |
| [Introduction of R basics](https://www.dropbox.com/scl/fi/uxq1y9q4ikzd6nikogr6h/R-Tutorial.pptx?rlkey=vb69pnvcdnwn25xxfxdp1ff1o&dl=0) | Kris Wang |
| [Introduction to Spatial Transcriptomics](https://www.dropbox.com/scl/fi/88vmnltzgkb1c3oa827ix/CSHL_ST_Introduction_07032024.pptx?rlkey=8cj2h5nz6qmcd03w5vudb14z2&st=wov2bdgl&dl=0) | Ping Xu |
| [scDNA data analysis using CopyKit](https://www.dropbox.com/scl/fi/xsd8n64qav7mow1yqurzj/CSHL_copykit.pdf?rlkey=e8ceum5ub2s44klkqmm0dsqgv&dl=0) | Kris Wang |



## Running workshop locally

Workshop materials can be easily run on the iMacs in the Hershey lab and we highly recommend you to do so. We made a [conda](https://docs.anaconda.com/miniconda/) environment with all the r-packages pre-installed for the workshop. 
[RStudio](https://posit.co/download/rstudio-desktop/) provides a user-friendly IDE for R-users. To launch RStudio, open a new terminal and make sure you are not in any conda environment by typing this in the terminal:
 ```bash
conda deactivate 
```
Then point RStudio to the R installed in the conda environment and launch RStudio IDE:
 ```bash
## run this if you are using iMac in Hershey Lab
export RSTUDIO_WHICH_R=/Users/admin/miniconda3/envs/course4.3/bin/R
## run this instead if you are using your own laptop 
export RSTUDIO_WHICH_R=/PATH/TO/WHERE/CONDA/INSTALLED/envs/course4.3/bin/R
open -na Rstudio
```

## Running workshop on server

All workshops can also be run on the CSHL cluster through Singularity images/containers, which can be pulled to other environments with Singularity. However, this is not supported on older versions of macOS. 

Therefore, the older iMac workstations have had RStudio and R 4.4* or 4.2* installed, as well as the libraries required for each of the hands-on workshops. If you would like to install R, RStudio, or Singularity on your own computer, TAs may be able to assist during off-hours for the course. 

**Note:** different versions of R and different library dependencies are required for each workshop; therefore, we suggest you first try using the Singularity containers. If you only want to install one version, install R 4.4 and Seurat 5, as that will work best for the data analysis part of the workshops.

Installing instructions for singularity can be found here: [https://docs.sylabs.io/guides/3.0/user-guide/installation.html](https://docs.sylabs.io/guides/3.0/user-guide/installation.html).

Macs and Windows machines require different virtual machines (VMs) in order to have the correct Linux kernel to run Singularity. After the VM is operational, you can install each of the environments.

## To download the environments just run the following code in the terminal:

```bash
singularity pull library://rmulqueen/cshl_course/scrna:latest #for scrna workshops
singularity pull library://rmulqueen/cshl_course/scdna:latest #for scdna workshops
singularity pull library://kris69w/cshl_course/spatial_celltrek:latest #for visium spatial workshops

singularity pull --arch amd64 library://akcasasent/cshl_course/cellranger8.sif:latest
singularity pull library://kris69w/cshl_course/spatial:latest #for curio spatial workshops 
```

Thanks from the Navin lab team and hopefully it goes smoothly!!

## Our on-site instructors:

| Nick | Aatish | Ryan | Ping | Yiyun | Kris |
| -- | -- | -- | -- | --| --| 
| <img src="https://navinlabcode.github.io/img/team/nick.jpg" alt="Nick" width=100> | <img src="https://navinlabcode.github.io/img/team/Aatish.jpg" width=100> | <img src="https://navinlabcode.github.io/img/team/Ryan.jpg" width=100>| <img src="https://navinlabcode.github.io/img/team/pingxu.jpg" width=100> | <img src="https://navinlabcode.github.io/img/team/yiyun.jpg" width=100> | <img src="https://navinlabcode.github.io/img/team/junke.jpg" width=100> |

## Our off-site instructors:

| Anna | Mitchell | Chenling | Jerome | Siyuan |
| -- | -- | -- | -- | --| 
| <img src="https://navinlabcode.github.io/img/team/anna2.jpg" width=100> | <img src="https://navinlabcode.github.io/img/team/Mitchael.jpg" width=100> | <img src="https://ca.slack-edge.com/T073P220Y-U05C59BJLJX-098b251028b0-512" width=100> | <img src="https://navinlabcode.github.io/img/team/jerome.jpg" width=100> | <img src="https://navinlabcode.github.io/img/team/siyuan.jpg" width=100> |

