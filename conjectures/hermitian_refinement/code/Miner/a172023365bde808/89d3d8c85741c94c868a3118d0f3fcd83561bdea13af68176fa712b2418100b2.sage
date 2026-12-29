from sage.all import *
import json

E = matrix(ZZ, 4, 4, [
    -2, 1, 0, 0,
     1,-2, 1, 1,
     0, 1,-2, 0,
     0, 1, 0,-2
])
G = block_diagonal_matrix(4*E, diagonal_matrix(ZZ, [-8, -8]))
assert G.is_symmetric()
assert G.nrows() == 6

Ginv = G.inverse()
assert G * Ginv == identity_matrix(QQ, 6)

M = 8 * Ginv
expected_M = matrix(ZZ, 6, 6, [
    -2,-2,-1,-1, 0, 0,
    -2,-4,-2,-2, 0, 0,
    -1,-2,-2,-1, 0, 0,
    -1,-2,-1,-2, 0, 0,
     0, 0, 0, 0,-1, 0,
     0, 0, 0, 0, 0,-1
])
assert M.change_ring(ZZ) == expected_M
assert all(M[i,j].denominator() == 1 for i in range(6) for j in range(6))

detG = G.det()
assert abs(detG) == 2**16
detM = M.change_ring(ZZ).det()
assert abs(detM) == 4

D, U, V = M.change_ring(ZZ).smith_form()
assert U * M.change_ring(ZZ) * V == D
assert U.det().abs() == 1 and V.det().abs() == 1
diag = [int(abs(D[i,i])) for i in range(6)]
assert diag == [1,1,1,1,2,2]

Mmod2 = M.change_ring(GF(2))
assert Mmod2.rank() == 4

result = {
    "E_det": int(E.det()),
    "abs_det_G": int(abs(detG)),
    "M": [[int(M[i,j]) for j in range(6)] for i in range(6)],
    "abs_det_M": int(abs(detM)),
    "smith_diagonal": diag,
    "rank_M_mod_2": int(Mmod2.rank())
}
print("RESULT: " + json.dumps(result, sort_keys=True))