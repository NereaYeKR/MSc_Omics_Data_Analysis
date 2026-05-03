#Description: Description: Write a fuction count_ov(sequence, motif) that works similar to str.count() method but is aware of overlaps between motifs (see Tests). count_ov should return a tuple with both the counts and a list with the positions where motifs start.

def count_ov (sequence, motif): 
    """
    Return a tuple with both the counts and a list with the positions where motifs start
    """
    if not motif: 
        return(0,[])
    count = 0
    positions = []
    for i in range(len(sequence)-len(motif)+1):
        if sequence[i:i+len(motif)] == motif: 
            count += 1
            positions.append(i)
    return (count, positions)


motif = 'ATAT'

print('GATATAT'.count(motif)) #Esto es con la funcion .count() sin usar count_ov
print(count_ov('GATATAT', motif)) #Respuesta: (2, [1, 3])
print(count_ov('GATATATATATGCATATATACTT', motif)) #Respuesta: (6, [1, 3, 5, 7, 13, 15])
print(count_ov('GAT', motif)) #Respuesta: (0, []) en este caso no se encuentra motif.
print(count_ov('GAT', '')) #Respuesta: (0, []) en este caso el motif: vacío. 

