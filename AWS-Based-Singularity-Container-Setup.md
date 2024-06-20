# You'll need a docker login and a AWS login.

Follow this to make a EC2 instance.
https://docs.aws.amazon.com/AWSEC2/latest/UserGuide/get-set-up-for-amazon-ec2.html

### Set these settings for the EC2 instance.
- Make with ubuntu
- Free tier 64bit (x86)
- t3.xlarge
- Generated pem
- 100gb gp2 storage
- Open inbound port 30000 for tcp

Change permissions for pem key-pair
```bash
chmod 400 ~/Downloads/newkey2.pem
```

ssh -i <path to pem> ubuntu@<public ip4>
```bash
ssh -i <YOURPEMKEY> ubuntu@<PUBLICIP>
 #these are my pem keys and public IPs for my EC2 instance, yours will differ
```


## Install singularity, go, and docker. Use docker to pull the ubuntu image
https://docs.sylabs.io/guides/latest/user-guide/quick_start.html
```bash
#install basics ##
# Ensure repositories are up-to-date
sudo apt-get update
# Install debian packages for dependencies
sudo apt-get install -y \
   autoconf \
   automake \
   cryptsetup \
   git \
   libfuse-dev \
   libglib2.0-dev \
   libseccomp-dev \
   libtool \
   pkg-config \
   runc \
   squashfs-tools \
   squashfs-tools-ng \
   uidmap \
   wget \
   zlib1g-dev \
   make

sudo apt-get install -y \
    gh

gh auth login
#follow prompts to login to github
```

```bash
## Install go ##
export VERSION=1.21.0 OS=linux ARCH=amd64 && \
  wget https://dl.google.com/go/go$VERSION.$OS-$ARCH.tar.gz && \
  sudo tar -C /usr/local -xzvf go$VERSION.$OS-$ARCH.tar.gz && \
  rm go$VERSION.$OS-$ARCH.tar.gz

echo 'export PATH=/usr/local/go/bin:$PATH' >> ~/.bashrc && \
  source ~/.bashrc

## Install singularity ##
export VERSION=4.1.0 && \
    wget https://github.com/sylabs/singularity/releases/download/v${VERSION}/singularity-ce-${VERSION}.tar.gz && \
    tar -xzf singularity-ce-${VERSION}.tar.gz && \
    cd singularity-ce-${VERSION}

./mconfig && \
    make -C builddir && \
    sudo make -C builddir install

## Install docker and use to pull the ubuntu image. ##
#Convert ubuntu image to sif file for building our own SIFs
cd 
curl -fsSL https://get.docker.com -o get-docker.sh
sudo sh ./get-docker.sh
sudo chmod 666 /var/run/docker.sock

```


# Detailed singularity file creations.

## Single cell RNA
Built off the rocker/rstudio docker file to have Rstudio support.

Contains:
* seuratv5
* copyKAT
* inferCNV
* harmony
* batchelor
* singleR
* fastMNN
* LIGER

based on https://github.com/davetang/learning_singularity/blob/main/rstudio/Singularity.def

scrna.def
```bash
Bootstrap: docker
From: rocker/rstudio:latest

%environment
    # set up all essential environment variables
    export LC_ALL=C
    export PATH=/opt/miniconda3/bin:$PATH
    export PYTHONPATH=/opt/miniconda3/lib/python3.9/:$PYTHONPATH

%post
 
    # update and install essential dependencies
    #apt-get -y update
    apt-get update && apt-get install -y automake \
    build-essential \
    bzip2 \
    wget \
    git \
    default-jre \
    unzip \
    zlib1g-dev \
    parallel \
    libhdf5-dev \
    libfl-dev

    # download, install, and update miniconda3
    wget https://repo.continuum.io/miniconda/Miniconda3-latest-Linux-x86_64.sh
    bash Miniconda3-latest-Linux-x86_64.sh -b -f -p /opt/miniconda3/
    rm Miniconda3-latest-Linux-x86_64.sh

    # activate conda
    export PATH="/opt/miniconda3/bin:$PATH"

    #build full conda environment for sif
    conda install -y -c conda-forge mamba 
    conda config --add channels bioconda
    conda config --add channels conda-forge
    
    # denotes installed in sandbox without error
    #install additional tools
    mamba install -y -f bioconda::bwa
    mamba install -y -f bioconda::samtools
    mamba install -y -f bioconda::bedtools
    mamba install -y -f bioconda::fastqc
    mamba install -y -f bioconda::multiqc
    mamba install -y -f anaconda::graphviz
    mamba install -y -f conda-forge::parallel
    mamba install -y -f conda-forge::ncurses 

    #install base R packages
    conda install -y -f r-base=4.2 #
    mamba install -y -f conda-forge::r-devtools
    mamba install -y -f conda-forge::r-remotes
    mamba install -y -f conda-forge::r-essentials
    mamba install -y -f conda-forge::r-biocmanager=1.30.19
    mamba install -y -f conda-forge::r-rlang
    mamba install -y -f conda-forge::r-ggplot2 

    #R utility libraries
    R --slave -e 'install.packages("circlize", repos="http://cran.us.r-project.org")' #
    R --slave -e 'install.packages("optparse", repos="http://cran.us.r-project.org")' #
    R --slave -e 'install.packages("patchwork", repos="http://cran.us.r-project.org")' #
    R --slave -e 'install.packages("plyr", repos="http://cran.us.r-project.org")' #
    R --slave -e 'install.packages("stringr", repos="http://cran.us.r-project.org")' #
    R --slave -e 'install.packages("tidyverse", repos="http://cran.us.r-project.org")' #
    R --slave -e 'install.packages("RColorBrewer", repos="http://cran.us.r-project.org")' #
    mamba install -y -f conda-forge::r-hdf5r #

    #Bioconductor packages through conda
    mamba install -y -f bioconda::bioconductor-biocparallel 
    mamba install -y -f bioconda::bioconductor-bsgenome.hsapiens.ucsc.hg38 
    mamba install -y -f bioconda::bioconductor-ensdb.hsapiens.v86 
    mamba install -y -f bioconda::bioconductor-org.hs.eg.db 
    mamba install -y -f bioconda::bioconductor-txdb.hsapiens.ucsc.hg38.knowngene 
    mamba install -y -f bioconda::bioconductor-decoupler 
    mamba install -y -f bioconda::bioconductor-scran 
    mamba install -y -f bioconda::bioconductor-infercnv 
    mamba install -y -f bioconda::bioconductor-complexheatmap 
    mamba install -y -f bioconda::bioconductor-biovizbase 
    mamba install -y -f bioconda::bioconductor-singler 
    mamba install -y -f bioconda::bioconductor-batchelor

    #Funner stuff!
    R --slave -e 'install.packages("rliger", repos="http://cran.us.r-project.org")' #
    R --slave -e 'devtools::install_github("welch-lab/RcppPlanc")'
    R --slave -e 'devtools::install_github("navinlabcode/copykat")'
    R --slave -e 'install.packages("Seurat", repos="http://cran.us.r-project.org")' #
    R --slave -e 'install.packages("harmony", repos="http://cran.us.r-project.org")'
    R --slave -e 'install.packages("R.utils", repos="http://cran.us.r-project.org")'
    R --slave -e 'remotes::install_github("satijalab/seurat-wrappers")'

    #install scvi-tools for integration
    conda create -n scvi-env \
    python=3.9 \
    conda-forge::scvi-tools \
    conda-forge::scanpy \
    python-igraph \
    leidenalg \
    conda-forge::scikit-misc

#Changelog v0.2:
#added changed r irlba and rmatrix installation due to an error in newer matrix installs. 

%labels
    Author Ryan Mulqueen
    Version v0.2
    MyLabel scRNA

```

To build the container and push to public repo:

```bash
sudo singularity build scrna.sif scrna.def

singularity key newpair #run once, generate key pair for signing sifs
#passphrase is cshl
singularity sign scrna.sif

singularity push scrna.sif library://rmulqueen/cshl_course/scrna:latest #push
singularity singularity pull --name cshl_scrna.sif library://rmulqueen/cshl_course/scrna #test pull
```


## Spatial transcriptomics

Built off the rocker/rstudio docker file to have Rstudio support.
Build on AWS and then add files on geo. This is because MDA blocked conda...

Contains:
* R 4.4
* seuratv5
* celltrek
* hdf5r
* arrow
* ggplot2
* patchwork
* dplyr
* remotes
* Banksy
* spacexr

Files:
* Allen Brainspan reference file. Location in container: /data/allen_scRNAseq_ref.Rds
* Preprocessed Spatial data file. Location in container: /data/braindataset.Rds

spatial.def
```bash
Bootstrap: docker
From: rocker/rstudio:latest

#%files
    #/volumes/USR2/Aatish/Projects/Curiodata/allen_scRNAseq_ref.Rds /data/allen_scRNAseq_ref.Rds
    #/volumes/USR2/Aatish/Projects/Curiodata/PingBraindatasetsketcheddownsampledwithBANKSYandRCTD.rds /data/braindataset.Rds
%post
    # update and install essential dependencies
    apt-get -y update
    apt-get update && apt-get install -y automake \
    build-essential \
    bzip2 \
    wget \
    git \
    default-jre \
    unzip \
    zlib1g-dev \
    parallel \
    libglpk40 \
    gfortran \
    curl

    # download, install, and update miniconda3
    wget https://repo.continuum.io/miniconda/Miniconda3-latest-Linux-x86_64.sh
    bash Miniconda3-latest-Linux-x86_64.sh -b -f -p /opt/miniconda3/
    rm Miniconda3-latest-Linux-x86_64.sh

    # install dependencies via conda
    export PATH="/opt/miniconda3/bin:$PATH"
    conda install -y -c conda-forge mamba 

    #install R packages
    mamba install -y -f conda-forge::r-base=4.4
    mamba install -y -f conda-forge::r-devtools
    mamba install -y -f conda-forge::r-remotes
    mamba install -y -f conda-forge::r-essentials
    mamba install -y -f conda-forge::r-biocmanager=1.30.19
    mamba install -y -f conda-forge::r-rlang
    mamba install -y -f conda-forge::r-ggplot2 

    #R utility libraries
    R --slave -e 'install.packages("remotes", repos="http://cran.us.r-project.org")' #
    R --slave -e 'install.packages("circlize", repos="http://cran.us.r-project.org")' #
    R --slave -e 'install.packages("optparse", repos="http://cran.us.r-project.org")' #
    R --slave -e 'install.packages("patchwork", repos="http://cran.us.r-project.org")' #
    R --slave -e 'install.packages("plyr", repos="http://cran.us.r-project.org")' #
    R --slave -e 'install.packages("stringr", repos="http://cran.us.r-project.org")' #
    R --slave -e 'install.packages("tidyverse", repos="http://cran.us.r-project.org")' #
    R --slave -e 'install.packages("RColorBrewer", repos="http://cran.us.r-project.org")' #
    mamba install -y -f conda-forge::r-hdf5r #
    mamba install -y -f conda-forge::r-arrow #
    #Funner stuff!
    R --slave -e 'install.packages("Seurat", repos="http://cran.us.r-project.org")' #
    R --slave -e 'install.packages("SeuratObject", repos="http://cran.us.r-project.org")' #
    R --slave -e 'install.packages("harmony", repos="http://cran.us.r-project.org")'
    R --slave -e 'install.packages("R.utils", repos="http://cran.us.r-project.org")'
    R --slave -e 'remotes::install_github("satijalab/seurat-wrappers")'
    R --slave -e 'remotes::install_github("prabhakarlab/Banksy",ref="devel")'
    R --slave -e 'devtools::install_github("dmcable/spacexr", build_vignettes = FALSE)'


%labels
    Author Ryan Mulqueen
    Version v0.1
    MyLabel SpatialTranscriptomics
```
```bash
sudo singularity build spatial.sif spatial.def
```



## Single cell DNA 

Contains:
* R 4.2
* seurat
* copykit

scdna.def

```bash
Bootstrap: docker
From: rocker/rstudio:latest

%environment
    # set up all essential environment variables
    export LC_ALL=C
    export PATH=/opt/miniconda3/bin:$PATH
    export PYTHONPATH=/opt/miniconda3/lib/python3.9/:$PYTHONPATH
    export LC_ALL=C.UTF-8
%post
    # update and install essential dependencies
    apt-get -y update
    apt-get update && apt-get install -y automake \
    build-essential \
    bzip2 \
    wget \
    git \
    default-jre \
    unzip \
    zlib1g-dev \
    parallel \
    libglpk40 \
    gfortran

    # download, install, and update miniconda3
    wget https://repo.continuum.io/miniconda/Miniconda3-latest-Linux-x86_64.sh
    bash Miniconda3-latest-Linux-x86_64.sh -b -f -p /opt/miniconda3/
    rm Miniconda3-latest-Linux-x86_64.sh

    # install dependencies via conda
    export PATH="/opt/miniconda3/bin:$PATH"
    conda install -y -c conda-forge mamba 
    mamba install -y -f bioconda::samtools #
    mamba install -y -f bioconda::bedtools #
    mamba install -y -f conda-forge::parallel #

    #install R packages
    mamba install -y -f conda-forge::r-base #=4.2
    mamba install -y -f conda-forge::r-devtools
    mamba install -y -f conda-forge::r-tidyverse
    #mamba install -y -f bioconda::bioconductor-ensdb.hsapiens.v86

    #R utility libraries
    R --slave -e 'install.packages("remotes", repos="http://cran.us.r-project.org")' #
    R --slave -e 'install.packages("circlize", repos="http://cran.us.r-project.org")' #
    R --slave -e 'install.packages("optparse", repos="http://cran.us.r-project.org")' #
    R --slave -e 'install.packages("patchwork", repos="http://cran.us.r-project.org")' #
    R --slave -e 'install.packages("plyr", repos="http://cran.us.r-project.org")' #
    R --slave -e 'install.packages("stringr", repos="http://cran.us.r-project.org")' #
    R --slave -e 'install.packages("tidyverse", repos="http://cran.us.r-project.org")' #
    R --slave -e 'install.packages("RColorBrewer", repos="http://cran.us.r-project.org")' #

    R --slave -e 'devtools::install_github("navinlabcode/copykit")'
    conda install -y -f --no-deps conda-forge::r-igraph
    conda install -y -f --no-deps bioconda::bioconductor-bluster
    conda install -y -f --no-deps bioconda::bioconductor-copynumber
    conda install -y -f --no-deps bioconda::bioconductor-ggtree
    wget https://github.com/navinlabcode/copykit/releases/download/v.0.1.2/copykit_0.1.2.tar.gz
    R --slave -e 'install.packages("copykit_0.1.2.tar.gz", repos = NULL)' # the install_github is broken so pulling from archive

%labels
    Author Ryan Mulqueen
    Version v0.1
    MyLabel Copykit 
```
```bash
sudo singularity build scdna.sif scdna.def
```