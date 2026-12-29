from itertools import combinations
import json

def minor_gcd(M, k):
    g = ZZ(0)
    count = 0
    for rs in combinations(range(M.nrows()), k):
        for cs in combinations(range(M.ncols()), k):
            d = M.matrix_from_rows_and_columns(list(rs), list(cs)).det()
            g = g.gcd(abs(d))
            count += 1
    assert count > 0
    return g

# Original basis (f,h,u1,u2,t1,t2)
Gorig = matrix(QQ, [
    [0, 4, 0, 0, 0, 0],
    [4, -4, 0, 0, 0, 0],
    [0, 0, -4, 0, 0, 0],
    [0, 0, 0, -4, 0, 0],
    [0, 0, 0, 0, 4, 0],
    [0, 0, 0, 0, 0, 4]
])

# New basis (f,h,u1,u2,t1,r) expressed in the original basis
P = matrix(QQ, [
    [1, 0, 0, 0, 0, 0],
    [0, 1, 0, 0, 0, 0],
    [0, 0, 1, 0, 0, QQ(1)/2],
    [0, 0, 0, 1, 0, QQ(1)/2],
    [0, 0, 0, 0, 1, QQ(1)/2],
    [0, 0, 0, 0, 0, QQ(1)/2]
])
assert abs(P.det()) == QQ(1)/2

G = P.transpose() * Gorig * P
A = matrix(ZZ, [[0, 4], [4, -4]])
B = matrix(ZZ, [
    [-4, 0, 0, -2],
    [0, -4, 0, -2],
    [0, 0, 4, 2],
    [-2, -2, 2, 0]
])
G_expected = matrix(ZZ, 6, 6)
for i in range(2):
    for j in range(2):
        G_expected[i, j] = A[i, j]
for i in range(4):
    for j in range(4):
        G_expected[i+2, j+2] = B[i, j]
assert G == matrix(QQ, G_expected)

assert abs(A.det()) == 16
assert B.det() == 64

A_Delta = [int(minor_gcd(A, k)) for k in range(1, 3)]
B_Delta = [int(minor_gcd(B, k)) for k in range(1, 5)]
G_Delta = [int(minor_gcd(G_expected, k)) for k in range(1, 7)]

assert A_Delta == [4, 16]
assert B_Delta == [2, 4, 16, 64]
assert G_Delta == [2, 4, 16, 64, 256, 1024]

def invariants(Delta):
    out = []
    prev = 1
    for D in Delta:
        assert D % prev == 0
        out.append(int(D // prev))
        prev = D
    return out

A_inv = invariants(A_Delta)
B_inv = invariants(B_Delta)
G_inv = invariants(G_Delta)
assert A_inv == [4, 4]
assert B_inv == [2, 2, 4, 4]
assert G_inv == [2, 2, 4, 4, 4, 4]

result = {
    "det_G": int(G_expected.det()),
    "det_P_abs": str(abs(P.det())),
    "A_Delta": A_Delta,
    "A_invariants": A_inv,
    "B_Delta": B_Delta,
    "B_invariants": B_inv,
    "G_Delta": G_Delta,
    "G_invariants": G_inv
}
print("RESULT: " + json.dumps(result, sort_keys=True))
