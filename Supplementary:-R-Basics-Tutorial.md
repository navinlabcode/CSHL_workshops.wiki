# Introduction to R

* R is one of the most used programming languages for statistical computing , data analysis and visualization
* R is free and open-source
* Runs on all major platforms
* Can import Python modules and/or scripts
* Pros and Cons for R:
  * Pros:
      * Ideal for data visualization
      * Huge community for developers
  * Cons:
      * Can take more time to get output
      * Memory-intensive
      * Not ideal for big data

Options for running R:
  * R console
  * Rstudio IDE

Some basic commands in R:
```R
?ls                                             #Get help of a specific function
help.search                                     #Search R help files for a word or phrase
heap(package = 'Seurat')                        #Find help for a package
getwd()                                         #Get the current working directory
setwd('/path/to/desired/directory')             #Set a new working directory as desired
install.packages('Seurat')                      #Download and install packages from CRAN
library(Seurat)                                 #Load packages
Seurat::RunPCA                                  #Call a specific function from a specific package
data(iris)                                      #Load a pre-built dataset
```

# Basic Operators in R
Rules for making variables in R:
 * It must not start with a number


```R
NumA=1                #Make a numeric variable NumA, and give it a value 1
NumB=2                #Make a numeric variable NumB, and give it a value 2
```

# Data Structures in R

# How to use loop in R

# References
https://www.r-project.org/about.html
https://www.geeksforgeeks.org/r-tutorial/?ref=lbp
https://www.codecademy.com/resources/docs/r/variables