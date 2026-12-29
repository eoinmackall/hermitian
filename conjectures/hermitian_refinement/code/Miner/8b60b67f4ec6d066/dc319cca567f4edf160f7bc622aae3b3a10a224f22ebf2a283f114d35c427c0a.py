import json
from fractions import Fraction

A = [
[0,4,0,0,0,0],
[4,-4,0,0,0,0],
[0,0,-4,0,0,-2],
[0,0,0,-4,0,-2],
[0,0,0,0,4,2],
[0,0,-2,-2,2,0],
]

def det_exact(M):
    M = [[Fraction(x) for x in row] for row in M]
    n = len(M)
    d = Fraction(1)
    sign = 1
    for k in range(n):
        p = next((i for i in range(k,n) if M[i][k] != 0), None)
        if p is None:
            return Fraction(0)
        if p != k:
            M[k], M[p] = M[p], M[k]
            sign = -sign
        pivot = M[k][k]
        d *= pivot
        for i in range(k+1,n):
            factor = M[i][k]/pivot
            for j in range(k+1,n):
                M[i][j] -= factor*M[k][j]
    return sign*d

d = det_exact(A)
assert d == -1024, d
# Independently check that the displayed matrix is symmetric and even on the diagonal.
assert all(A[i][j] == A[j][i] for i in range(6) for j in range(6))
assert all(A[i][i] % 2 == 0 for i in range(6))
print("RESULT: " + json.dumps({"det": str(d), "abs_det": abs(int(d)), "index": abs(int(d))}, sort_keys=True))