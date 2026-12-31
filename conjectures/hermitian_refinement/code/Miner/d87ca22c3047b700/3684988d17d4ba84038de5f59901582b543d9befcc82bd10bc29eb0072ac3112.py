import json
import sympy as sp
from sympy.matrices.normalforms import smith_normal_form
L = sp.Matrix([[-2,-1,0,0,0,0],[-1,-2,-1,0,0,0],[0,-1,-2,-1,0,0],[0,0,-1,-2,-1,0],[0,0,0,-1,-2,-2],[0,0,0,0,-2,-4]])
M = sp.Matrix([[-2,-2],[-2,-4]])
SL = smith_normal_form(L)
SM = smith_normal_form(M)
assert L.det() == 4
assert M.det() == 4
assert list(SL.diagonal()) == [1,1,1,1,2,2]
assert list(SM.diagonal()) == [2,2]
# rank over F_2 via exact row reduction
def rank_mod2(A):
    B = [[int(A[i,j]) % 2 for j in range(A.cols)] for i in range(A.rows)]
    r = 0
    for c in range(A.cols):
        p = next((i for i in range(r, A.rows) if B[i][c]), None)
        if p is None:
            continue
        B[r], B[p] = B[p], B[r]
        for i in range(A.rows):
            if i != r and B[i][c]:
                B[i] = [(x+y) % 2 for x,y in zip(B[i], B[r])]
        r += 1
    return r
assert rank_mod2(L) == 4
assert rank_mod2(M) == 0
result = {'det_L': int(L.det()), 'det_M': int(M.det()), 'SNF_L': [int(x) for x in SL.diagonal()], 'SNF_M': [int(x) for x in SM.diagonal()], 'rank_L_mod2': rank_mod2(L), 'rank_M_mod2': rank_mod2(M)}
print('RESULT: ' + json.dumps(result, sort_keys=True))