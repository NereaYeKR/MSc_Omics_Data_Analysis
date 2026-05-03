# Description: Write a function that returns a list with all the words of lenght k contained in the query.


def kmers(query, k):
    """
    Returns a lpist with all the words of lenght k contained in the query
    """
    result = []
    for i in range(len(query) - k + 1):
        result.append(query[i : i + k])
    return result


print(kmers("QLNFQLMSAGQLQ", 3))
# Respuesta: ['QLN', 'LNF', 'NFQ', 'FQL', 'QLM', 'LMS', 'MSA', 'SAG', 'AGQ', 'GQL', 'QLQ']
print(kmers("QLNFQLMSAGQLQ", 4))
# Respuesta: ['QLNF', 'LNFQ', 'NFQL', 'FQLM', 'QLMS', 'LMSA', 'MSAG', 'SAGQ', 'AGQL', 'GQLQ
