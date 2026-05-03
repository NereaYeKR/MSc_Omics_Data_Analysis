
# 2. Exercises Efficient Programming --------------------------------------

##2.1Exercise Part I -----------------------------------------------------

install.packages("microbenchmark") #En primer lugar instalo el paquete 
library(microbenchmark) #abro el paquete

#1.Here we propose two ways to compute the square root of a vector. Which do you think will be fastest? Which will be slowest? Use microbenchmarking to test your answers.

x <- 1:10 #Creo un vector numérico que incluye números del 1 al 10

summary(microbenchmark(
  opt1 <- x^(1/2),
  opt2 <- exp(log(x)/2),
  times= 10000
  )) #uso microbenchmark para ver cuál de las 2 expresiones es más rápida, repitiendo las operaciones un total de 10000 veces. 

#Respuesta: como puedo observar en min (tiempo mínimo de ejecución sobre evaluaciones de tiempos),  x^(1/2) es más rápida (504 nanosegundos) y exp(log(x)/2) es más lenta (552nanosegundos)

#                 expr  min  lq     mean median  uq   max neval cld
#1       opt1 <- x^(1/2) 504 530 666.9921    539 552 38030 10000  a 
#2 opt2 <- exp(log(x)/2) 552 582 817.5033    591 608 43230 10000   b

#2. Use microbenchmarking to rank the basic arithmetic operators (+, -, *, /, and ^) in terms of their speed.

#Para ello defino dos variables a y b  con las cuales haré operaciones que usen los operadores aritméticos básicos.

a <- 18 #No le puedo llamar x porque ya ha sido definida anteriormente. Entonces uso letras. 
b <- 5 

summary(microbenchmark(
  suma = a + b, 
  resta= a - b, 
  multipl = a * b, 
  division = a / b, 
  potencia= a ^ b, 
  times = 10000
)) #uso microbenchmark para ver qué operador aritmético es más rápida, repitiendo las operaciones un total de 10000 veces. 

#Respuesta: Como puedo observar la + y - son las más rápidas, seguida de la /, en tercer lugar * y por último ^. 

#expr min  lq     mean median  uq   max neval cld
#1     suma 100 120 160.0871    125 128 30010 10000  a 
#2    resta 100 120 141.7458    125 128 28818 10000  a 
#3  multipl 101 120 147.4656    124 128 28775 10000  a 
#4 división 100 119 151.3304    124 127 31678 10000  a 
#5 potencia 179 201 261.8516    203 207 29884 10000   b

#3.You can change the units .... your intuition for performance?

#Quiero cambiar la unidad de nanosegundo a evaluaciones por segundo (eps) 

#Sabemos que segundos es mayor que nanosegundos por lo que un nº menor de nanosegundos indica que la operacion es más rapida,
#mientras que un nº mayor de evaluaciones por segundo (eps) indica que la operación es mñas rápida. 

summary(microbenchmark(
  opt1 <- x^(1/2),
  opt2 <- exp(log(x)/2),
  times= 10000,
  unit = "eps"
)) #Es igual que el apartado 1 solo que indico que la unidad sea eps. (segundos)

#Respuesta: Como podemos observar el nº de segundos es mayor en opt1 > opt2, por lo tanto es coherente con el apartado 1. Un nº mayor de segundos indica que la operación se ha ejecutado más veces por segundo, por lo que es más rápida. 
                  #expr      min      lq    mean  median      uq     max neval cld
#1       opt1 <- x^(1/2) 22213.34 1792115 1796892 1851852 1908397 2024291 10000  a 
#2 opt2 <- exp(log(x)/2) 21668.47 1564945 1610763 1715266 1742160 1841621 10000   b

summary(microbenchmark(
  suma = a + b, 
  resta= a - b, 
  multipl = a * b, 
  división = a / b, 
  potencia= a ^ b, 
  times = 10000, 
  unit = "eps"
))

#Respuesta: Como podemos observar la potencia es la que obtiene un número menor de repeticiones por segundo por lo que es la más lenta como sucedía en el apartado 2. 
#Mientras que la suma es la que obtiene un mayor nº de repeticiones, la más rápida. 

#expr      min      lq    mean  median      uq      max neval cld
#1     suma 32641.34 7812500 8077615 8196721 8620690 10309278 10000  a 
#2    resta 19785.52 7812500 8056657 8196721 8620690 10638298 10000  a 
#3  multipl 31790.44 7812500 8089108 8196721 8620690 10416667 10000  a 
#4 división 31410.98 7874016 8097191 8196721 8695652 10416667 10000  a 
#5 potencia 13672.97 4830918 4830045 4950495 5181347  5649718 10000   b


##2.2 Exercises Part II --------------------------------------------------

montecarlo_conloop <- function(N = 1e5) {
  hits <- 0
  for (i in 1:N) {
    U1 <- runif(1)
    U2 <- runif(1)
    if (U2 < U1^2) {
      hits <- hits + 1
    }
  }
  area_estimate <- hits / N
  return(area_estimate)
} 
#Planteo el enunciado con un loop. En el que la función se llamará montecarlo_conloop y tiene un parámetro que es N=100000. Luego inicializo con hits = 0  (como indica el enunciado). 
#Pongo que para i en 1:N, genere N pares de puntos (U1 y U2) y  haciendo uso de runif (1) distribuido uniformemente [0,1] y la condicion de if, del enunciado. Y el área. 

montecarlo_conloop() #Obtengo un valor de 0.33276 (adimensional)

montecarlo_sinloop <- function(N = 1e5) {
  U1 <- runif(N)
  U2 <- runif(N)
  hits <- sum(U2 < U1^2)
  area_estimate <- hits / N
  return(area_estimate)
} 
#Planteo el enunciado sin un loop.  En el que la función se llamará montecarlo_sinloop y tiene un parámetro que es N=100000. U1 <- runif (N), genera N números aleatorios uniformenete distribuidos, al igual que U2. 
# hits <- sum(U2 < U1^2) cuenta cuántos puntos están por debajo de la curva. Compara los valores de U2 con U1^2 y suma (sum) los casos en los que U2 es menor. 

montecarlo_sinloop() #Obtengo un valor de 0.33454 (adimensional)

#Para calcular el tiempo, lo hago de la siguiente manera, aunque ya sabemos por la teoría:
#"using a loop involves multiple function calls for each element, resulting in slower performance due to the cumulative effect of numerous calls." por lo que será más rápido sin loop. 

summary(microbenchmark(
  con_loop = montecarlo_conloop(1e5), 
  sin_loop = montecarlo_sinloop(1e5),
  times = 100
))

#Respuesta: Como podemos observar la opción sin loop es mucho más rápida ( 2.503492 nanosegundos), que la opción con loop (159.539943 nanosegundos)
#     expr        min         lq       mean    median         uq        max neval cld
#1 con_loop 159.539943 170.219345 176.290800 173.45660 178.099688 243.864328   100  a 
#2 sin_loop   2.503492   2.654106   2.954527   2.80324   2.956756   6.892585   100   b

# 3.Exercises Object-oriented Programming ---------------------------------

##3.1 Preliminary Exercises ----------------------------------------------

#1. Define a S3 generic function called whoami.

whoami <- function(obj) {
  UseMethod("whoami") 
} #Es una función genérica que no imprime nada, solo decide a qué método llamar segun la clase del obj.

#2. Define some tagged methods for this generic function. For example: whoami.student, whoami.teacher, in addition to a default method which displays the message “I don’t know who I am”.

whoami.student <- function(obj) {
  cat("This is a student\n")
} #Defino el método etiquetado para los objetos de clase "student"

whoami.teacher <- function(obj) {
  cat("This is a teacher\n")
} #Defino el método etiquetado para los objetos de clase "teacher"

whoami.default <- function(obj) {
  cat("I don´t know who I am\n")
} #Defino el método etiquetado que se ejecutará cuando el objeto tenga una clase no reconocida (para nuestro caso que no sea ni student ni teacher)

#3.Tag two objects (e.g., persons), p1 = “Juan” and p2 = “Maria”, by their class members.

p1 <- list(name = "Juan") 
p2 <- list (name = "María")

#4. Assign a class student to p1 and p2

attr(p1, "class") <- "student" #Defino la clase estudiante para el p1.
attr(p2, "class") <- "student" #Defino la clase estudiante para el p2.

#5. Change the class of p1 to teacher

attr(p1, "class") <- "teacher" #Remplazo la clase anterior de p1 y ahora será teacher. 

whoami(p1) #Para comprobar que funciona, escribo whoami(p1), me identifica el tipo de objeto y me devuelve "This is a teacher"
whoami(p2) #De la misma manera me identifica que el objeto p2, pertenece a la clase student. 

#Mientras que si defino un nuevo objeto al que no le he asignado clase, pues me imprimirá "I don´t know who I am". 

p3 <- list (name = "Nerea") 
whoami(p3) #I don´t know who I am

##3.2 Advanced Exercises -------------------------------------------------

#1. Suppose... variance

stats <- function(x) {
  n <- length(x)
  p <- mean(x)
  mean_val <- n * p
  sd_val <- sqrt(n * p * (1 - p))
  return(list(mean = mean_val, sd = sd_val, n = n))
} 
#Creo la función con los datos del enunciado. Siendo n, el nº de ensayos, p la probabilidad de éxito, mean_val la media binomial. 
#El enunciado me da la fórmula de la varianza, pero me pide la sd que es la raíz cuadrada de la varianza, de ahí (sqrt) (square root)

#2. Generate... function.

set.seed(123) #Creo valores aleatorios/random
x <- rbinom(100, 1, 0.3) #A la x le asigno que es una binomial con n=100, media= 1 y probabilidad = 0.3 (enunciado)
#como nos dice que usemos stats (anteriormente definida), pues solo print (stat (x))

print(stats(x)) # obtemos la siguiente lista en la que nos devuelve la media, sd y n. 
#Respesta: 
#$mean
#[1] 29

#$sd
#[1] 4.537621

#$n
#[1] 100 #Tiene sentido porque le hemos dicho que n=100. 

#3. What happen if we apply the stats function to normal data? (Hint: use the rnorm function) Are the results correct?

set.seed(123)
x <- rnorm(100, 0, 1)
print(stats(x))
#Respuesta: Obtenemos el siguiente resultado, pero es erróneo porque en la fórmula que usamos de la sd es solo para distribución binomial y no para la distribucion normal. 

#$mean
#[1] 9.040591

#$sd
#[1] 2.867624

#$n
#[1] 100 

#4. Define ... for its data type.

stats_binomial <- function(x) {
  n <- length(x)
  p <- mean(x)
  mean_val <- n * p
  sd_val <- sqrt(n * p * (1 - p))
  return(list(mean = mean_val, sd = sd_val, n = n))
} #Igual que el primer apartado solo que le añado binomial, para diferenciarla de la normal. 

stats_normal <- function(x) {
  n <- length(x)
  mean_val <- sum(x) / n
  var_val <- sum((x - mean_val)^2) / (n - 1) 
  sd_val <- sqrt(var_val)
  return(list(mean = mean_val, sd = sd_val, n = n))
} #Defino la función con la forma en la que se calcula la media y la sd que es la raiz cuadrada (sqrt) de la varianza. 

#5. Assign the corresponding...binomial distribution (y2).

setClass("normal", slots = c(values = "numeric")) 
#Con el comando setClass es la forma de definir una clase S4 en la que indico primero la clase: normal, luego los componentes y el tipo de clase de los compoenntes, que es numérica. 
setClass("binomial", slots = c(values = "numeric")) 
#Con el comando setClass es la forma de definir una clase S4 en la que indico primero la clase: binomial, luego los componentes y el tipo de clase de los compoenntes, que es numérica.

y1 <- new("normal", values = rnorm(100)) 
#Creo el objeto y1 (S4) de clase normal, con el comando new. Que tiene un slot llamado values y dentro de dicho slot está el vector generado por rnorm (100)
y2 <- new("binomial", values = rbinom(100, 1, 0.3)) 
#Creo el objeto y2 (S4) de la clase binomial con el comando new. Que tiene un slot llamado values y dentro de dicho slot está el vector generado por rbinom(100, 1, 0.3)

#Anotación mía: para acceder al vector uso y1@values, que me dará el vector numérico con 100 valores. 

#6. Define a generic function... type of data. 

#Partimos de la teoría que para definir una función genérica: setGeneric ("nombre") se usa para definir una función genérica S4 con un nombre. 
#Los argumentos se especifican en Funtion y standardGeneric indica que la función debe buscar el método adecuado, definido con setMethod. 

#Para definir un método: setMethod ("stats"), es para indicar el nombre de la función genérica. Signature: la clase específica. 
#Funtion la funcion del método y con cat (cuerpo del método) se muestran los resultados en la consola.  

setGeneric("stats", function(object) standardGeneric("stats")) #En primer lugar defino la función genérica llamada stats (como dice el enunciado).  

#Definimos los 3 métodos que el enunciado nos pide: normal, binomial y uno predeterminado para manejar tipos de datos desconocidos. 

setMethod("stats", signature = "normal", function(object) {
  values <- object@values  # Accedemos al slot 'values'
  n <- length(values)
  mean_val <- sum(values)/n
  sd_val <- sqrt(sum((values-mean_val)^2)/(n-1))
  cat("Distribution type: Normal\n")
  cat("Mean:", mean_val, "\n")
  cat("SD:", sd_val, "\n")
  cat("n:", n, "\n")
})  
#object@values, como indicaba arriba (En anotacion mía) esto sirve para acceder al slot "values".
#mean_val y sd_val es igual que en el apartado 4 solo que en la sd_val sustiuyo directamente la fórmula de la var y le aplico la raíz cuadrada (sqrt).
#con la función cat (muestar texto y valores numéricos). Ej. cat("Mean:", mean_val, "\n") como texto va a aparecer Mean: y mean_val aparecerá el valor de la media 
#y "\n" indica un salto de línea.
          
setMethod("stats", signature = "binomial", function(object) {
  values <- object@values
  n <- length(values)
  p <- mean(values)
  mean_val <- n*p
  sd_val <- sqrt(n*p*(1-p))
  cat("Distribution type: Binomial\n")
  cat("Mean:", mean_val, "\n")
  cat("SD:", sd_val, "\n")
  cat("n:", n, "\n")
}) 
#object@values, como indicaba arriba (En anotacion mía) esto sirve para acceder al slot "values".
#las siguientes 4 líneas ya han sido descritas anteriormente en el apartado 4 
#Y cat cumple la misma función que en el método anteriormente descrito. 

setMethod("stats", signature = "ANY", function(object) {
  cat("Error: Unknown data type\n")
})

# setMethod ("stats"), es para indicar el nombre de la función genérica. Signature: "ANY" indica para qué clase se aplica el método, 
#que en este caso como nos pedia el enunciado vamos a crear un método que por defecto se apique a cualquier clase que no tenga un método definido. 
#cat("Error: Unknown data type.\n") nos imprimirá en al consola el mensaje Error: Unknown data type

#7.Apply this generic function to y1 and y2.

stats(y1) #Obtenemos la siguiente respuesta, ya que se le ha aplicado el método normal:

#Distribution type: Normal
#Mean: -0.1075468 
#SD: 0.9669866 
#n: 100 

stats(y2) #Obtenemos la siguiente respuesta, ya que se le ha aplicado el método binomial:

#Distribution type: Binomial
#Mean: 28 
#SD: 4.489989 
#n: 100 

#8. Generate a data vector y3 and apply the stats function to this data vector. What happened?

y3 <- rnorm(100)
stats(y3) # Obtenemos "Error: Unknown data type" porque ese vector no tiene una clase asignada y aplica el método stats en el que la clase es ANY. 
