import json
M = matrix(ZZ, [[0,4,4,0,0,0],[4,16,0,0,0,0],[4,0,32,0,0,0],[0,0,0,2,0,0],[0,0,0,0,-2,0],[0,0,0,0,0,-2]])
U = matrix(ZZ, [[1,0,0,0,0,1],[0,1,0,0,1,0],[9,1,-1,1,0,0],[-9,-1,1,0,0,0],[0,-1,0,0,0,0],[8,1,-1,0,0,0]])
V = matrix(ZZ, [[0,0,0,0,-1,-4],[0,0,0,0,0,1],[0,0,0,-1,0,-13],[0,0,1,2,0,0],[0,-1,0,0,-2,0],[-1,0,0,-2,0,-24]])
D = matrix(ZZ, [[2,0,0,0,0,0],[0,2,0,0,0,0],[0,0,2,0,0,0],[0,0,0,4,0,0],[0,0,0,0,4,0],[0,0,0,0,0,48]])
assert U*M*V == D
assert abs(U.det()) == 1
assert abs(V.det()) == 1
assert M.det() == -6144
assert D.det() == 6144
result = {'M_det': int(M.det()), 'U_det': int(U.det()), 'V_det': int(V.det()), 'D_diagonal': [int(D[i,i]) for i in range(6)], 'verified': True}
print('RESULT: ' + json.dumps(result, sort_keys=True))