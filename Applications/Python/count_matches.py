#Description: Description: Given two sequences seq1 and seq2, count the number of positions in which seq1 and seq2 contain the same residue (as if it was a sequence alignment). Display both sequences with an additional line containing * when there is a match. Assume seq1 and seq2 have the same length.

def count_matches(seq1, seq2): 
    """
    Count the number of positions in which seq1 and seq2 contain the same residue
    """
    match_count = 0 
    match_indicator = ""

    for i in range(len(seq1)): 
        if seq1[i] == seq2[i]:
            match_count += 1
            match_indicator += "*"
        else: 
            match_indicator += " "
    
    print(seq1)
    print(seq2)
    print(match_indicator)
    print(f"found {match_count} matches as indicated by *")

    return " " 

seq1 = "AAAAAAAA"
seq2 = "AGCTATAA"
print(count_matches(seq1, seq2)) 
#Resultado: 
#AAAAAAAA
#AGCTATAA
#*   * **
#found 4 matches as indicated by *

seq1 = "AAAAAAAA"
seq2 = "TTTTTTTT"
print(count_matches(seq1, seq2))
#Resultado: 
#AAAAAAAA
#TTTTTTTT

#found 0 matches as indicated by *
