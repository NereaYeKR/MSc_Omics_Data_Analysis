#Description : In 1983, Hawley & McClure identified that middle gene promoters in bacteriophage T4 had two consensus sequences: a MotA box with the sequence TTGATT centered at position -30 and the sequence TAnAnT (n: any base) centered at position -10 relative to the transcriptional start site. 

import re
from Complementary import reverse_compl 

def read_fasta(filename):
    """
    Read the genome in fasta format and return a the sequence as a string
    """
    dna = ""
    with open(filename, "r") as f:
        for line in f:
            if not line.startswith(">"): 
                dna += line.strip()
    return dna

dna_seq = read_fasta('sequence.fasta') 

def find_matches(motif,dna): 
    """"
    Find the motif in both strands, returns two lists of matches
    """
    motif_forward = re.findall(motif, dna)
    motif_reverse = re.findall(motif, reverse_compl(dna))
    
    return motif_forward, motif_reverse

#Una vez definidas las funciones que nos pedía el enunciado, procedo a ponerlas a prueba con los test que me da la carpeta de "exercise colection"

print(len(dna_seq)) #Resultado: 168903
print(find_matches('A.', 'AGTAGTTGAG')) #Resultado:: (['AG', 'AG', 'AG'], ['AA', 'AC'])
print(find_matches('TA', 'AGTAGTTGAG')) #Resultado:: (['TA'], ['TA'])
