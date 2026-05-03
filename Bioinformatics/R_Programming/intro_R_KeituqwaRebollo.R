
# Part I ------------------------------------------------------------------

1.#Code to execute a script called “myscript.R”

source("myscript.R")

2.#Code to assign the value A to a variable x

x <- "A"

3.#Code to generate a sequence from 7 to 30 with increment 3

seq(7,30, 3)

4.#Code to obtain information about function glm

help(glm)

5.#Code to list all the objects in the current environment

ls()

6.#Code to remove all objects

rm(list = ls())

7.#Code to specify the following path to the working directory: C:
  
setwd("C:/")
  
8.#Create a vector x containing the numbers 1, 2, 1, 1, 1, 2

myVec <- c(1,2,1,1,1,2)
x <- myVec

9.#Create a vector y containing the words yes, no, no, yes, no

myVec2 <- c("yes", "no", "no", "yes", "no")
y <- myVec2

10.#Compute the number of elements in vector y

length(y)

11.#Code to obtain the sequende of integer numbers from 10 to 25

z <- (10:25)

12.#Use the function rep() to generate the sequence 1, 2, 1, 2, 1, 2

rep(c(1,2), 3)

13.#Code to generate the sequence 1, 1, 1, 2, 2, 2

rep(c(1,2), each = 3)

14.#Code to generate a sequence containing 7 yes and 5 no

my_sequence <- c(rep("yes",7), rep("no",5))

15. #Code to obtain the sequence 40, 35, 30, 25, 20, 15, 10

seq_values <- seq(to=10, from=40, by=-5)


# Part II -----------------------------------------------------------------

setwd("/Users/nereaye/Desktop/Uvic/2.Bioinformatics/1.R\ Programming\ for\ Bioinformatics/")
getwd()

1. #Input the text file using read.table, assigning the input to a variable pdata.

pdata=read.table("pData.txt", header = TRUE, sep = " ")

2.#Find the class of the variables pheno and sex. Convert them into factors using as.factor.

class(pdata$pheno)
class(pdata$sex)
pdata$pheno <- as.factor(pdata$pheno)
pdata$sex <- as.factor(pdata$sex)

3. #Show the 10 first values of the variable “age”.

head(pdata$age, 10)

4. #Repeat the previous values, each 3 times.

rep(head(pdata$age, 10), each =3)

5.#Create a new data.frame “pdata_subset” containing the first 20 rows.

pdata_subset <- pdata[1:20, ]

6. #Add in the previous dataset a new column of random values “Values”, that goes from 0.05 to 0.95.

pdata_subset$Values <-runif(nrow(pdata_subset), min = 0.05, max = 0.95)


7.#Create a new matrix “Data_matrix” containing the information of the variables “X1”, “X3” and “X5”, uniquely for the last 10 observations of the original “pdata” dataset.

n <- nrow(pdata)
Data_matrix <- as.matrix(pdata[(n-10+1):n, c("X1", "X3", "X5")])
                        
8.#Print a sentence indicating the dimensions (rows and columns) of the matrix. Use the function print, paste, nrow and ncol to do so. The sentence should be “The matrix has XXXX rows and XXX columns”.

print(paste("The matrix has", nrow(Data_matrix), "rows and", ncol(Data_matrix), "columns"))

