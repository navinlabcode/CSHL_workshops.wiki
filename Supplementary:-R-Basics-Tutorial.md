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
 * It must not start with a number or underscore(_).
 * The name can be a combination of letters, numbers, period(.) and underscore(_). (no hyphen(-))
 * Variable names are case-sensitive.
 * If the first letter of name is period, the second letter cannot be a number.
 * Words that are already in use (such as TRUE / FALSE / print) cannot be used as variable names.


```R
NumA=24                # Make a numeric variable NumA, and give it a value 24
NumB=37                # Make a numeric variable NumB, and give it a value 37
NumA <- 24             # Assign value with arrow sign
24   -> NumA           # Forward assignment
NumA + NumB            # Sum two variables
NumA - NumB            # Subtract two variables
NumA * NumB            # Multiply two variables
NumA / NumB            # Divide two variables
NumA ^ 2               # Exponentiation of a variable

```

# Data Structures in R
## The most essential data structures used in R include: 
* Arrays
  * Vectors  (uni-dimensional array)
  * Matrices (two-dimensional array)
* Lists
* Dataframes
* Tibbles
* Factors

### Vectors
Vectors are Uni-dimentional array of **fixed data type**

Creating Vectors:
```R
VecA = c(10,20,30,40,50)                               # Make a numeric vector VecA
VecB = c("R2-D2","C-3PO","BB-8","IG-11","K-2SO")       # Make a string vector VecB
VecC = 1:5                                             # Make a numeric vector between 2 numbers
VecD = 1.1:5.5                                         # You can see that elements have an interval 1
VecE = seq(2,8, by=2)                                  # Make a vector between 2 and 8, with interval 2
VecF = rep(2,3)                                        # Make a vector with 2 repeated for 3 times
VecG = rep(c(2,3),3)                                   # Make a vector with a combination repeated for 3 times
```
![image](https://github.com/navinlabcode/CSHL_workshops/assets/21364179/5e4ad976-51ca-4f61-a71f-479f2bf1e748)
![image](https://github.com/navinlabcode/CSHL_workshops/assets/21364179/3210062a-d0e5-4b36-a811-5f70253e0efb)
![image](https://github.com/navinlabcode/CSHL_workshops/assets/21364179/ed5b55f2-c684-4c6c-86b2-fe7d400f0a21)
![image](https://github.com/navinlabcode/CSHL_workshops/assets/21364179/74b810b9-6a5a-48ae-a8c8-41be05642aca)
![image](https://github.com/navinlabcode/CSHL_workshops/assets/21364179/10771358-6c8f-4cab-af63-c1a89a5ba3da)

Functions you can do with vectors:
```R
VecB = c("R2-D2","C-3PO","BB-8","IG-11","K-2SO")
sort(VecB)
rev(VecB)
VecB<-sort(VecB)
VecA = c(10,20,30,40,50)
table(VecA)
VecG = rep(c(2,3),3) 
table(VecG)
unique(VecG)
length(VecG)                                   # Show the number of elements in matrix VecG
```
 
### Matrices
```R
matrix(1:9)                                    # Make a matrix
matrix(1:9,nrow=3,ncol=3)                      # How does it differ from the last command?
matrix(1:9, 3, 3)                              # This will deliver the same outcome
matrix(1:9,nrow=3,ncol=3,byrow=TRUE)           # How does it differ from the last command?
MaxA <- matrix(1:9,nrow=3,ncol=3,byrow=TRUE)   # Make a matrix MaxA with 3rows and 3 columns 
diag(c(6, 1, 6), 3, 3)                         # Make a diagonal matrix with 3 rows and 3 columns, filled by elements (6, 1, 6)
diag(1, 3, 3)                                  # Make a diagonal matrix with 3 rows and 3 columns, filled by element 1
dim(MaxA)                                      # Show the dimensions of matrix MaxA
length(MaxA)                                   # Show the number of elements in matrix MaxA
```
### List

### Data frames

### Tibbles

### Factors


# How to use loop in R

# References
https://www.r-project.org/about.html 

https://www.geeksforgeeks.org/r-tutorial/?ref=lbp 

https://www.codecademy.com/resources/docs/r/variables

https://www.starwars.com/databank/