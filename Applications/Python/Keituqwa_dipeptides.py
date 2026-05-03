#Send your version (or your better attempt of solving) of dipeptides.py.  
# It should be uploaded in .py format. Jupyter Notebooks will not be graded. 
# Before sending check that the programs run by typing (on the linux shell)$ python xxxxxx.py

residues = "NYR" #Este es mi string de residuos que he cogido la Asparagina (A), la Tirosina (Y) y la arginina (R)
dipeptides = [] #Creo una lista vacia con los dipéptidos que me creará a partir del residues y que será la respuesta del ejercicio

for primera in residues:
    print("Primera letra:", primera) #Creo un for loop de la primera letra de mi string residues. Para verlo.
for segunda in residues: 
    print("Segunda letra:", segunda) #Creo un for loop de la segunda letra de mi string residues. Para verlo.

#Para unir los dos: 
for primera in residues: 
    for segunda in residues: 
        dipeptides = primera + segunda 
        print (dipeptides) #Creo un for lopp final que combina las dos letras. 
        #Aparecerán en la lista dipeptide, previamente definida como vacia que ahora estará llena con los posibles combinaciones de N,Y,R. 

#Respuesta: 
# NN
# NY
# NR
# YN
# YY
# YR
# RN
# RY
# RR
