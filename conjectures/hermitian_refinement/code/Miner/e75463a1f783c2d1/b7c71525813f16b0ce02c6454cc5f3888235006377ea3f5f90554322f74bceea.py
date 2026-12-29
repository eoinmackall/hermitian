import json

G = [
    [0,4,0,0,0,0],
    [4,-4,0,0,0,2],
    [0,0,-4,0,0,-2],
    [0,0,0,-4,0,-2],
    [0,0,0,0,4,2],
    [0,2,-2,-2,2,0],
]
P = [
    [0,0,-1,0,-1,-1],
    [0,0,0,-1,0,0],
    [0,0,0,0,-1,0],
    [0,0,0,0,0,-1],
    [0,1,0,1,-1,-1],
    [1,-1,0,-2,2,2],
]

def matmul(A,B):
    return [[sum(A[i][k]*B[k][j] for k in range(len(B))) for j in range(len(B[0]))] for i in range(len(A))]

def transpose(A):
    return [list(row) for row in zip(*A)]

def det(A):
    # Exact Bareiss-style fraction-free elimination via permutations for 6x6.
    from itertools import permutations
    n = len(A)
    total = 0
    for sigma in permutations(range(n)):
        inversions = sum(sigma[i] > sigma[j] for i in range(n) for j in range(i+1,n))
        term = 1
        for i in range(n):
            term *= A[i][sigma[i]]
        total += (-1 if inversions % 2 else 1)*term
    return total

Pt = transpose(P)
H = matmul(Pt,G)
Pg = matmul(H,P)
expected = [
    [0,2,0,0,0,0],
    [2,0,0,0,0,0],
    [0,0,0,4,0,0],
    [0,0,4,0,0,0],
    [0,0,0,0,0,4],
    [0,0,0,0,4,0],
]
d = det(P)
assert d == -1, d
assert Pg == expected, Pg
# Verify symmetry and all entries directly, and inverse integrality via adjugate/det if desired.
assert all(Pg[i][j] == Pg[j][i] for i in range(6) for j in range(6))
result = {"det_P": d, "P^T_G_P": Pg, "matches_expected": True}
print("RESULT: " + json.dumps(result, sort_keys=True))