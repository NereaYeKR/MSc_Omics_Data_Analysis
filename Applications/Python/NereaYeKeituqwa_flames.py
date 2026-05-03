#Description: Define a functoin reading_frames() which takes as arguments a position (0, 1 or 2) and a DNA/RNA (str) and returns a list with the triplets that would be translated into protein. 

def reading_frames(position, sequence):
    """
    Returns a list with the triplets that would be translated into protein
    """
    triplets = []
    for i in range(position,len(sequence)-2,3):
        triplet = sequence[i:i+3]
        triplets.append(triplet)
    return triplets

sequence = "GTGATTAA"
print(reading_frames(0,sequence)) #Respuesta: ['GTG', 'ATT']
print(reading_frames (1,sequence)) #Respuesta: ['TGA', 'TTA']
print(reading_frames (2,sequence)) #Respuesta: ['GAT', 'TAA']

