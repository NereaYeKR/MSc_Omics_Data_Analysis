#Description: Given a sequence, count how many times the base is the same as in the previous position. 

def count_repeated(sequence): 
    """
    Count how many times the base is the same as in the previous position
    """
    count = 0
    for i in range(1,len(sequence)):
        if sequence[i] == sequence [i-1]:
            count +=1
    return count

seq1 = "AACGTTCAA"
seq2 = "ACGTACGT"
resultado1= count_repeated(seq1)
resultado2 = count_repeated(seq2)
print(resultado1) #Obtengo un resultado de 3 
print (resultado2) #Obtengo un resultado de 0 

