
# 2.1 Exercises I ---------------------------------------------------------

#1

function1 <- function(p, alpha, x0) {
  Q <- x0 * (1-p)^(-1/alpha-1)
  return(Q)
}

#Escribo una función llamada function1 que es la expresion matemática del enunciado y return para que me devuelva el valor de Q cuando le asigne valores a los parámetros. 

#2

function2 <- function(p, alpha, x0, lower.tail = TRUE) {
  if (lower.tail == FALSE) {
    p <- 1 - p
  }
  Q <- x0 * (1-p)^(-1/alpha-1)
  return(Q)
}

#Si lower tail es false, primero va a calcular el valor de p (1-p) y luego el valor de Q, pero si lower tail es verdadera directamente calculará el valor de Q. 

#3 

function3 <- function(p, alpha, x0, lower.tail = TRUE) {
  if (lower.tail == FALSE){
    p <- 1-p
  }
  Q <- function1(p, alpha, x0)
  return(Q)
}

#La primera parte es que la funcion 3 es igual que la funcion 2, donde lower tail = T. Es similar a la anterior solo que en este caso en vez de poner la expresion matemática de Q, pongo la function1 junto a los parámetros. 

#4 

function4 <- function(p, alpha, x0, lower.tail = TRUE) {
  stopifnot(p >= 0 & p <= 1)
  stopifnot(alpha > 1)
  stopifnot(x0 > 0)
  if (lower.tail == FALSE){
    p <- 1-p
  }
  Q <- function1(p, alpha, x0)
  return(Q)
}

#La primera parte es que la funcion 4 es equivalente a la 3 donde lower tail es = T. Y luego con stopifnot definino las condiciones del enunciado. 
#stopifnot, es una funcion que valida las condiciones y detiene la ejecucion de la funcion. Si todas son T obtenemos el valor de Q, mientras que si alguna es F no obtenemos el valor de Q. 
#En el primer caso p mayor o igual a 0 y p menor o igual a 1. Alfa mayor que 1 y x0 mayor que 0. 

#5

function5 <- function(n, alpha, x0, lower.tail = TRUE) {
  Q_values <- numeric(n)
  for (i in 1:n) {
    p <- runif(1, 0, 1)
    Q_values[i] <- function4(p, alpha, x0, lower.tail)
  }
  return(Q_values)
}

# Creo function5 con el parámetro n que llama a function4 con lower.tail = TRUE.
# Q_values <- numeric(n) crea un vector vacío de tamaño n. 
# El for loop recorre//bucle cada posición del vector, y en cada interación genera un valor aleatorio p de una distribución uniforme con runif(1, 0, 1). 
# Calcula el valor de Q correspondiente. Al final, la función devuelve el vector con los n valores de Q, return(Q_values)

#6

function6 <- function(n, alpha, x0, lower.tail = TRUE){
  p <- runif(n, 0, 1)  
  Q_values <- function4(p, alpha, x0, lower.tail = TRUE)
  return(Q_values)
}

# Creo function6 equivalente a la function5 (lower tail = T). p <- runif(n, 0, 1) Generar n valores aleatorios de una distribución uniforme entre 0 y 1. Y el resto igual sin el for loop. 

#7

function7 <- function(n, alpha, x0, lower.tail = TRUE){
  p <- runif(n, 0, 1)  
  Q_values <- function4(p, alpha, x0, lower.tail = TRUE)
  mean_val <- mean(Q_values)
  sd_val <- sd(Q_values)
  return(list(mean = mean_val, sd = sd_val))
}

# Creo function7 equivalente a la function6 (lower tail = T). En la que defino Q_values y luego le indico que calcule la media y la desviación estandar y que me devuelva una lista de la media y la sd. 

#8

function8 <- function(n, alpha, x0, prob, lower.tail = TRUE){
  p <- runif(n, 0, 1)  
  Q_values <- function4(p, alpha, x0, lower.tail = TRUE)
  quantile_val <- quantile(Q_values, probs = prob)
  return(quantile_val)
}

# Creo function8 equivalente a la function6 (lower tail = T).  
# quantile_val <- quantile(Q_values, probs = prob) pongo probs = prop porque el enunciado nos pide para una propabilidad dada, mientras que si no lo pusiese calcularía todos los cuantiles (0%, 25%, 50%, 75%, 100%).
  
#9

function9 <- function(n, alpha, x0, color = "purple", lower.tail = TRUE){
  p <- runif(n, 0, 1)  
  Q_values <- function4(p, alpha, x0, lower.tail = TRUE)
  hist(Q_values, col = color, main = "Histogram of Q values", xlab = "Q values")
}
# Creo function9 equivalente a la function6 (lower tail = T). 
#En la que quiero que me genere un histograma con el color definido en parámetros (se puede cambiar), con el título Histogram of Q values y el eje x Q values. 


# 2.2 Exercises II --------------------------------------------------------

setwd("/Users/nereaye/Downloads/") #Selecciono el directorio. 
datoset1 <- read.table("WA2_OmicsDataExercisesII.txt", header=T, sep="") #Cargar el archivo txt 
head(datoset1) #Ver las primeras líneas del archivo. 
colnames(datoset1) #Ver el nombre de las columnas. 

#Step 1

length <- lapply(datoset1, length) #Aplica la función de longitud a cada columna del datoset1 y la respuesta nos la da como una lista. 
length
#Respuesta: Como podemos observar todas las columnas tienen una longitud de 4900 elementos. 
#$Gene_ID
#[1] 4900

#$Gene_Name
#[1] 4900

#$Expression_Value
#[1] 4900

#$Fold_Change
#[1] 4900

#$p_Value
#[1] 4900

#$Sample_ID
#[1] 4900

#$Treatment
#[1] 4900

#Step 2 

col_mean <- function (datoset1) {
  cols <- c("Expression_Value", "Fold_Change", "p_Value")
  mean_val <- apply(datoset1[, cols], 2, mean)
  return(mean_val)
}#Creo una función en la que defino las columnas que voy a usar, y luego se le aplica la media (apply) a las columnas seleccionadas (2: columnas) (1:filas)

mean_val <- col_mean(datoset1)
mean_val
#Respuesta: 
# Expression_Value      Fold_Change          p_Value 
# 0.49968005       1.22749671       0.02538688 

#Esta es otra manera alternativa de hacerlo sin función.

mean_value <- apply(datoset1[, c("Expression_Value", "Fold_Change", "p_Value")], 2, mean) #Aplica la misma función (media) a las columnas (2) seleccionadas( Expression_Value, Fold..)
mean_value 
#Respuesta: Los valores medios son: 
# Expression_Value      Fold_Change          p_Value 
# 0.49968005       1.22749671       0.02538688 

#Step 3 

muestra87 <- subset(datoset1, Sample_ID == "Sample87")[, c("Expression_Value", "Fold_Change", "p_Value")] #Crear data frame con las columnas indicadas en c() y donde Sample_ID es Sample87
muestra87 #Observo que los datos han sido seleccionados correctamente. 
matrix87 <- sapply(muestra87, function(x) c(Min = min(x), Max = max(x))) #sapply, aplica la función a cada columna de muestra87 La función consiste en calcular el min y max de cada columna y el resultado será una matriz porque es sapply y no lapply. 
matrix87
#Resultado: 
# Expression_Value Fold_Change      p_Value
# Min        0.1462821   0.6101216 0.0002698155
# Max        0.8227174   1.7549902 0.0308171384

#Step 4

genid_exp <- split(datoset1$Expression_Value, datoset1$Gene_ID) #Creo una lista donde cada gen tiene los valores de expresión de cada gen. 
genid_exp 
medgen <- sapply(genid_exp, mean) #Sapply aplica la función (mean) a cada elemento de la lista (que son valores numéricos) 
medgen
#Resultado 
# Gene1     Gene2     Gene3     Gene4     Gene5     Gene6     Gene7 
# 0.4985590 0.5142249 0.4860517 0.4921925 0.4853904 0.5190528 0.5022892 

#Step 5

ids_unicos <- unique(datoset1$Gene_ID) #Selecciono los IDs únicos y obtengo que son 7 (Gene1-Gene7)
gene_list <- list() #Creo una lista vacía, que será en la que luego tras hacer el forloop apareceran los Gene_ID y los Gene_Name.

for (i in ids_unicos) {
  nombres <- datoset1$Gene_Name[datoset1$Gene_ID == i]
  gene_list[[i]] <- unique(nombres)
} #Selecciono os nombres asociados a ID y guardo el nombre único en la lista previamente creada (gene_list)

length(gene_list) #Miro la longitud y efectivamente es 7, como indicaba el enunciado. 
gene_list #Respuesta: esta es la lista obtenida: 

#$Gene1
#[1] "ALDH1A1"

#$Gene2
#[1] "TP53"

#$Gene3
#[1] "EGFR"

#$Gene4
#[1] "BRCA1"

#$Gene5
#[1] "MYC"

#$Gene6
#[1] "PTEN"

#$Gene7
#[1] "KRAS"

#Step 6 

geneid_and_names <-split(datoset1$Gene_Name, datoset1$Gene_ID) #Creo una lista con el nombre de los genes y gene Id. 
gene_names_unicos <- sapply(geneid_and_names, unique) #Con la función sapply aplico uniq para eliminar los duplcados de la lista geneid_and_names . 
length(gene_names_unicos) 
gene_names_unicos
#Respuesta:Compruebo la longitud y sale 7 

#Gene1     Gene2     Gene3     Gene4     Gene5     Gene6     Gene7 
#"ALDH1A1"    "TP53"    "EGFR"   "BRCA1"     "MYC"    "PTEN"    "KRAS" 

#Steap 7 

#CON FOR LOOP

avg_gt_loop <- function(x, gt) {
  valores <- c()          
  for (i in x) {
    if (i > gt) valores <- c(valores, i)  
  }
  mean(valores)         
}

#La función se va a llamar avg_gt_loops y los parámetros van a ser x y gt.
#valores <- c() crea un vector vacío donde guardaremos los valores mayores que gt. 
# El for recorre /bucle cada valor i del vector x
# if i>gt Esto comprueba si el valor cumple la condicion de ser >gt y valores <- c(valores, i)  añade los valores que la cumplen. 
# mean(valores)  calcula la media de los valores

#SIN LOOP

avg_gt_noloops <- function(x, gt) {
  valores_gt <- x[x > gt]      
  mean(valores_gt)               
} 

#La función se va a llamar avg_gt_noloops y los parámetros van a ser x y gt.
#Definimos la variable "valores_gt" que selecciona solo los valores de x que cumplan la condición de que x>gt (condicion del enunciado)
#Definimos la función que es que calcule la media 

#Calculate the average of the expression

resultado_loop <- avg_gt_loop(datoset1$Expression, 0.25) #Con el for loop e if 
resultado_loop #0.6207691

resultado_noloop <- avg_gt_noloops(datoset1$Expression, 0.25) #Sin loop 
resultado_noloop # 0.6207691

#Which one of them is faster?

system.time(avg_gt_loop(datoset1$Expression, 0.25))
#Respuesta: 
#user  system elapsed 
#0.024   0.006   0.031 

system.time(avg_gt_noloops(datoset1$Expression, 0.25))
#Respuesta: 
#user  system elapsed 
#0.001   0.000   0.000 

#Conclusión: avg_gt_noloop ha salido que es más rapida y además es más eficiente.
#Justificación en la teoria del Wekly 2: "Consejo: Reemplace los bucles explícitos con funciones de aplicación para mejorar la legibilidad y la eficiencia."

