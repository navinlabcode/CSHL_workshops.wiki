## Welcome to the 2026 Single Cell and Spatial Omics Workshop!

Below is our schedule for the next three days:

<img width="900" height="1000" alt="image" src="https://github.com/user-attachments/assets/2f51c847-56a6-42fe-b023-512befa0c2b6" />

Here are the list of workshops we will be covering:

| Workshop | Instructors |
| :--- | :--- |
| [1 scRNA: Processing Basics](https://github.com/navinlabcode/CSHL_workshops/wiki/1-scRNA:-Processing-Basics) |Chenling Tang |
| [2 scDNA: CopyKit](https://github.com/navinlabcode/CSHL_workshops/wiki/2-scDNA:-CopyKit) | Nico Boudoin |
| [3 scRNA: Copy Number Inference](https://github.com/navinlabcode/CSHL_workshops/wiki/3-scRNA:-Copy-Number-Inference)| Rui Ye |
| [4 scRNA: Integration](https://github.com/navinlabcode/CSHL_workshops/wiki/4-scRNA:-Integration)| Ryan Mulqueen |
| [5 Spatial RNA: VisiumHD](https://github.com/navinlabcode/CSHL_workshops/wiki/5-Spatial-RNA:-VisiumHD-%E2%80%90-Mouse-Brain-2026) | Aatish Thennavan | 
| [6 Spatial RNA: Xenium](https://github.com/navinlabcode/CSHL_workshops/wiki/6.-Xenium-(5K)-in-situ) | Ping Xu |

| Lecture | Instructors |
| :--- | :--- |
| [Single Cell Genomics Overview](https://github.com/user-attachments/files/21048226/SIngle_cell_genomics_NAVIN_short_2025.pdf) | Nick Navin |
| [Introduction to Spatial Transcriptomics](https://www.dropbox.com/scl/fi/ndr4xt8rs5c1vlnpu7cuz/Spatial-Sequencing-Lecture-CSHL-2025_mod.pdf?rlkey=7r7ov2qd55ob7xs30dj1kpy4z&st=zt273vxq&dl=0) | Aatish Thennavan |
| [scDNA data analysis using CopyKit](https://www.dropbox.com/scl/fi/xsd8n64qav7mow1yqurzj/CSHL_copykit.pdf?rlkey=e8ceum5ub2s44klkqmm0dsqgv&dl=0) | Kris Wang |

<!--

// RM Commented out instructions until we know how they are going to run it.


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
-->

Thanks from the Navin lab team and hopefully it goes smoothly!!

## Our instructors:

| Nick | Aatish | Ryan | Nico | Ping | Rui | Mitchell | Chenling | Jerome | 
| -- | -- | -- | -- | -- | -- | -- | -- | -- |
| <img src="https://navinlabcode.github.io/img/team/nick.jpg" alt="Nick" width=100> | <img src="https://navinlabcode.github.io/img/team/Aatish.jpg" alt="Aatish" width=100> | <img src="https://navinlabcode.github.io/img/team/Ryan.jpg" alt="Ryan" width=100> | <img src="https://github.com/user-attachments/assets/98b817ee-9a6c-4019-8302-08181e181b1a" alt="Nico" width=100> | <img src="https://github.com/user-attachments/assets/f58bd130-6646-4f92-973b-3db70796876a" alt="Ping" width=100> | <img src="https://navinlabcode.github.io/img/team/ruiye.jpg" alt="Rui" width=100> | <img src="https://navinlabcode.github.io/img/team/Mitchael.jpg" width=100> | <img src="https://ca.slack-edge.com/T073P220Y-U05C59BJLJX-098b251028b0-512" width=100> | <img src="https://navinlabcode.github.io/img/team/jerome.jpg" width=100> | 

## Our Teaching Assistant:
| Xiang | Cole | Minsoo |
| -- | -- | -- |
| <img src="https://github.com/user-attachments/assets/66089da9-0d0d-4828-9681-8d89da5c9c67" alt="Xiang" width=100> | <img src="https://github.com/user-attachments/assets/c89d73d6-ca16-49d2-a697-b61c0a81e201" alt="Cole" width=100> |
 <img src="https://github.com/user-attachments/assets/a9bfc53d-2d25-4853-8450-7be1d43e2158" alt="Minsoo" width=100> |
