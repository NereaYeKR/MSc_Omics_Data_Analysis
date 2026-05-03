#Description: Create a module with the functions compl(seq), reverse(seq) and rev_compl(seq) that return the complementary sequence, the reverse and the reverse complementary respectively.

def complementary_strand(dna): 
    """
    Returns the complementary srand of a DNA sequence
    """
    complement_nt = {'A': 'T', 'T': 'A', 'G':'C', 'C':'G'}
    compl = ''
    for nt in dna: 
        compl += complement_nt[nt]
    return compl


def reverse(dna): 
    """
    Returns the reverse of a DNA sequence 
    """
    return dna [::-1]

def reverse_compl(dna): 
    """"
    Returns the reverse complement of a DNA sequence
    """
    return reverse(complementary_strand(dna))