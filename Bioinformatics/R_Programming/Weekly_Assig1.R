
# 2.1 Exercises I ---------------------------------------------------------

vec = c("ENSG00000141510.13","ENSG0000019967.th","at9.ENSG00000223548", "ENSG00000223972.5", "ENSG00000155657","AWR.ENSG0000019687","ENSG0000069867.th7","00000223549","ensg00000144537**13")

# a) Identify the position(s) in the vector that contain a gene ID starting with letters followed by a dot (.).

posiciones_ID <- grep("^[A-Za-z]+\\.", vec) #Busca elemntos en el vector que empiecen por 1 o más letras mayuscula/minuúscula seguidas de un punto, en el vector "vec"
posiciones_ID #El 6 elemento es el que cumple las características del enunciado AWR.ENSG0000019687 empieza por letras y le sigue un punto. 

# b) In the second element of the vector, find the position where the substring th appears.

posicion_th <- regexpr("th", vec[2]) #Busca la primera coincidencia en el vector, en la segunda posición como me indica el enunciado. 
posicion_th #aparece en la posición 16. 

# c) Which elements of the vector start with letters?

elementos_letras <- grep("^[A-Za-z]", vec, value = TRUE)#Busca que elementos del vector empiezan por una letra mayuscula o minúscula y con value = T para ver los valores reales (elementos del vector)
elementos_letras #Respuesta: 
[1] "ENSG00000141510.13"  "ENSG0000019967.th"   "at9.ENSG00000223548"
[4] "ENSG00000223972.5"   "ENSG00000155657"     "AWR.ENSG0000019687" 
[7] "ENSG0000069867.th7"  "ensg00000144537**13"

# d) Write a code to count the number of digits in each element of the vector ‘vec’.

digit_count <- sapply(gregexpr("[0-9]", vec), function(x) sum(x > 0)) #Busca todas las posiciones donde aperecen dígitos en cada elemento del vector. 
#Luego para cada elemento de la lista x cuenta cuántas posiciones son mayores que 0 (funtion y sum). 
#Por útimo sapply aplica la función a cada elemento del vector 

digit_count #Respuesta: 13 10 12 12 11 10 11 11 13 

# e) Extract only the numeric values from the vector vec.

valores_numericos <- gsub("[^0-9]", "", vec) #Elimina todo lo que no sea un dígito, dejando solo los números en cada elemento del vector
valores_numericos #Respuesta: 
[1] "0000014151013" "0000019967"    "900000223548"  "000002239725" 
[5] "00000155657"   "0000019687"    "00000698677"   "00000223549"  
[9] "0000014453713"

# f) Create a logical vector that checks if each element of vec is numeric (i.e., only contains digits). The result should be a vector of TRUE or FALSE values.

vecl <- grepl("^[0-9]+$",vec) #Devuelve un vector lógico de elementos del vector que empiecen (^)) y terminen ($) por 1 o más dígitos(+). 
vecl #Respuesta:FALSE FALSE FALSE FALSE FALSE FALSE FALSE  TRUE FALSE

# g) Create a new vector containing only the elements of vec that include the symbol **.

onlysymbol <- grep("\\*\\*",vec,value=T) #Con value = T para ver los valores reales (elementos del vector)
onlysymbol #respuesta: "ensg00000144537**13" 

# h) Calculate the mean of the numeric elements in the vector vec, ignoring non-numeric entries.

#Con el vector valores_numericos del apartado e. 

valores_numericos <- as.numeric((valores_numericos)) #Convierte a clase numérica
class(valores_numericos) #Verifica la clase
mean(valores_numericos) #Respuesta: 100003576171  

# i) Create a logical vector indicating whether each element of vec contains the letter "t".

vecl_t <- grepl("t",vec)
vecl_t #Respuesta: [1] FALSE  TRUE  TRUE FALSE FALSE FALSE  TRUE FALSE FALSE

# j) Find elements of the vector that end with letters followed by digits. 

vectornyl <- grep("[a-z][0-9]$", vec, value = T) #Devuelve los valores reales del vector (value=T) que terminan ($) en una letra seguida de número ([a-z][0-9]). 
vectornyl #Respuesta:"ENSG0000069867.th7"

# k) Convert all lowercase letters in vec to uppercase.

mayusculas <-toupper(vec) #Converte todos los caracteres de vec a mayúscula. 

mayusculas #Respuesta: 
[1] "ENSG00000141510.13"  "ENSG0000019967.TH"   "AT9.ENSG00000223548"
[4] "ENSG00000223972.5"   "ENSG00000155657"     "AWR.ENSG0000019687" 
[7] "ENSG0000069867.TH7"  "00000223549"         "ENSG00000144537**13"

# l) Clean gene IDs to match standard Ensembl format by removing trailing version numbers.

IDs <- grep ("ENSG0", vec, value = T) #Creo el vector con los elementos que quiero limpiar 
IDsantes <-gsub("^[A-Za-z0-9]{3}\\.", "", IDs) #Eliminar todo lo que empiece por letra mayuscula o minuscula o díguito antes del punto  y el {3} porque es lo que tienen en común los dos elementos de mi vector. 
IDfinal <- gsub("\\..*", "", IDsantes) #.*  significa cualquier cosa (dígito o caracter) que venga después. Gsub: eliminar todo desde el primer punto hasta el final. 

# m) List all .txt files in your current working directory. 

txt_files <- list.files(pattern ="\\.txt$") 


# 2.2 Exercise II ---------------------------------------------------------

#Step 1. Install and load the R package readxl from CRAN.

install.packages("readxl") #instalo esto para que pueda leer el archivo excel. 
library(readxl) #cargo el paquete anteriormente instalado

#Step 2. Import the tables WAI_GeneExpression.xlsx and WAI_Phenotypic2025.xlsx into R.

setwd("/Users/nereaye/Downloads/") #le defino el directorio 
getwd() #compruebo que está ahí correctamente 
WAI_GeneExpression <- read_excel("WAI_GeneExpression2025.xlsx") 
WAI_Phenotypic <- read_excel(("WAI_Phenotypic.xlsx"))

#Step 3. Determine how many individuals and genes are included in the WAI_GeneExpression.xlsx dataset.

dim(WAI_GeneExpression) #Hay un total de 1000 genes y 100 individuos, porque una de las columnas es Gene y no se cuenta. 

#Step 4. Modify the names for genes, changing the format from “Gene.X” to “Gene_X”.

colnames(WAI_GeneExpression)
WAI_GeneExpression$Gene <- gsub("Gene\\.", "Gene_", WAI_GeneExpression$Gene) #cambio de Gene. a Gene_

#Step 5. Merge the two tables based on common individuals and store the result in a new object.

WAI_GeneExpression_t <- t(WAI_GeneExpression) #Trasnpongo WAI_GeneExpression, las filas pasan a columnas y las columnas a filas. 
WAI_GeneExpression_t <- as.data.frame(WAI_GeneExpression_t) #Convertir a data frame para poder manipularla fácilmente. 
colnames(WAI_GeneExpression_t) <- WAI_GeneExpression_t[1, ] #Asigno los nombres de las columnas usando la primera fila del data.frame (Asi me ahorro el paste0 y el dim, además en este caso porque eran genes, pero si son ID no podría hacer eso, perdería información)
WAI_GeneExpression_t <- WAI_GeneExpression_t[-1, ] #Elimino la fila porque ya la usamos para los nombres de columnas. 
WAI_GeneExpression_t$Individuos <- rownames(WAI_GeneExpression_t) #creo columna llamada "Individuos" para poder hacer merge. 
MergedData <- merge(WAI_Phenotypic, WAI_GeneExpression_t, by = "Individuos")

#Step 6. Convert Sex and DiseaseStatus columns to factor.

class(MergedData$Sex) #Es un carácter 
class(MergedData$DiseaseStatus) #Es un carácter 
MergedData$Sex <- as.factor(MergedData$Sex) #para convertirlo a factor
class(MergedData$Sex) #Ahora ya sí es un factor
MergedData$DiseaseStatus <- as.factor(MergedData$DiseaseStatus)
class(MergedData$DiseaseStatus)

#Step 7. Calculate the proportion of females and males in the merged data frame.

freq_absoluta <- table(MergedData$Sex)
freq_absoluta #Nos aporta un resultado de 51 Mujeres y 49 Hombres
freq_relativa <- prop.table(freq_absoluta) 
100*freq_relativa #el 51% son mujeres y el 49% hombres

#Step 8. Determine the proportion of disease and healthy individuals by gender.

freq_absolutah <- table(MergedData$Sex, MergedData$DiseaseStatus)
freq_absolutah #Obtengo que hay 26 mujeres enfermas y 25 son sanas, mientras que 25 hombres están sanos y 24 enfermos 
freq_relativah <- prop.table(freq_absolutah) 
freq_relativah

#Step 9. Create a new dataset named “dis” containing all individuals with values greater than 8 in ‘Gene_101’ column and ‘Disease’ in ‘DiseaseStatus’ column. Determine how many individuals remain in this new dataset.

dis <- MergedData[MergedData$gene_101 > 8 & MergedData$DiseaseStatus == "Disease", ]
num_individuos <- nrow(dis) 
num_individuos#Quedan un total de 11 individuos. 

#Step 10. Calculate the mean and standard deviation of ‘Gene_500’ column

class(MergedData$gene_500) #nos dice que es un caracter asique convertir a numeric
MergedData$gene_500 <- as.numeric(MergedData$gene_500) #lo convierto a numeric
mean <- mean(MergedData$gene_500) 
mean #obtengo un valor de 10.32192
sd <- sd(MergedData$gene_500) 
sd #obtengo un valor de 2.091267

#Step 11. Generate a boxplot to compare the expression of ‘Gene_500’ by sex within the “dis” dataset. Customize your plot to your preference and save it as a PDF file.

class(dis$gene_500)
dis$gene_500 <- as.numeric(dis$gene_500)
pdf("gene500_by_sex.pdf")  
boxplot(gene_500 ~ Sex, data= dis,
        col = c("pink", "blue"),
        main = "Expression of gene_500 by Sex",
        xlab = "Sex",
        ylab = "gene_500 expression level")
dev.off()

#Step 12. Write the ‘dis’ data frame into both a tab-delimited text file, comma-delimited text file, and Excel file.

write.table(dis, file = "dis_data.txt", sep = "\t", row.names = FALSE)
write.csv(dis, file = "dis_data.csv", row.names = FALSE)
install.packages("writexl")
library(writexl)
write_xlsx(dis, path = "dis_data.xlsx")

#Step 13. Load each one of the previous files into R. Use arguments accordingly to avoid ID column is loaded as factor, while other character strings are correctly loaded as factors

dis_tab <- read.delim("dis_data.txt", 
                      stringsAsFactors = TRUE,
                      colClasses = c(Individuos = "character"))
dis_csv <- read.csv("dis_data.csv", 
                    stringsAsFactors = TRUE,
                    colClasses = c(Individuos = "character"))
dis_excel <- read_excel("dis_data.xlsx", 
                        col_types = c("text", rep("guess", ncol(dis)-1)))


# 3. Exercises Basic Plots ------------------------------------------------

snpdataset <- read.table("SNPdataset.txt", header=T, sep="")
head(snpdataset)
colnames(snpdataset)

png("Distribution of gene expression levels.png")
hist(snpdataset$GENE_EXPRESSION,
     col = "pink",
     main = "Distribution of Gene Expression Levels",
     xlab = "GENE_EXPRESSION",
     ylab = "Frequency")
dev.off()

snpdataset_barplot <- table(snpdataset$SNP1, snpdataset$GENDER) #para hacer un barplot hay que convertirlo a vector o matriz
png("Genotype Distribution by Gender.png")
barplot(snpdataset_barplot, beside = TRUE, col=c("pink","blue"),
        main = "Genotype Distribution by Gender",
        xlab = "SNP1",
        ylab = "Count")
dev.off()

png("Gene expression by gender.png")
boxplot(GENE_EXPRESSION ~ GENDER, data= snpdataset,
        col = c("yellow", "orange"),
        main = "Gene Expression by gender",
        xlab = "GENE_EXPRESSION",
        ylab = "GENDER",
        horizontal = TRUE)
dev.off()

colors <- c("CC" = "green", "CT" = "purple", "TT" = "orange")
png("GeneExpression.png")
plot(snpdataset$GENE_EXPRESSION, snpdataset$AGE,
     col = colors[snpdataset$SNP1],  
     pch = 16,                        
     xlab = "GENE_EXPRESSION",
     ylab = "AGE",
     main = "Age vs Gene Expression by SNP1")
dev.off()

