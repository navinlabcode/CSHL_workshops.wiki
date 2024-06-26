<img src="https://www.cshl.edu/wp-content/uploads/2018/07/CSHL-Standard-display.png">

# Welcome to the 2024 Cold Spring Harbor Single Cell Course wiki! (Navin lab parts).

We'll be covering most of the single-cell RNA seq/spatial transcriptomics parts of the course.
Here are the workshops we'll be covering:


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
| [Introduction to Spatial Transcriptomics](https://www.dropbox.com/scl/fi/jgedvo57hjuk9hs3vrw2u/CSHL_ST_Introduction_0703.pptx?rlkey=j0jxi4euw42mgn1rs9w6gp73d&st=y8jlk7vg&dl=0) | Ping Xu |
| [scDNA data analysis using CopyKit](https://www.dropbox.com/scl/fi/xsd8n64qav7mow1yqurzj/CSHL_copykit.pdf?rlkey=e8ceum5ub2s44klkqmm0dsqgv&dl=0) | Kris Wang |

All workshops will be run on the CSHL cluster through singularity images (though they can be pulled to any environment with singularity). 

## To download the environments just run the following code:

```bash
singularity pull library://rmulqueen/cshl_course/scrna:latest #for scrna workshops
singularity pull library://rmulqueen/cshl_course/scdna:latest #for scdna workshops
singularity pull library://kris69w/cshl_course/spatial_celltrek:latest #for visium spatial workshops
#singularity pull library://rmulqueen/cshl_course/spatial:latest #for curio spatial workshops #not yet hosted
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

