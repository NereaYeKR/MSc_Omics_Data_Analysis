# Description: Write a function score_seqs(seq1, seq2, match, mismatch) that computes the alignment score between two sequences (seq1 and seq1) using a match and a mismatch score. Both sequeces should have the same lenght; otherwise the score should be 0.


def score_seqs(seq1, seq2, match, mismatch):
    """
    Computes an alignment score using match and mismatch values
    """
    if len(seq1) != len(seq2):
        return 0
    score = 0
    for i in range(len(seq1)):
        if seq1[i] == seq2[i]:
            score += match
        else:
            score += mismatch
    return score


print(score_seqs("THEFASTCAT", "THEFASTCAT", 1, -1))  # Respuesta: 10
print(score_seqs("THEFASTCAT", "THELASTCAT", 1, -1))  # Respuesta: 8
print(score_seqs("THEFASTCAT", "THELASTRAT", 1, -1))  # Respuesta: 6
print(score_seqs("THEFASTCAT", "THE", 1, -1))  # Respuesta: 0
