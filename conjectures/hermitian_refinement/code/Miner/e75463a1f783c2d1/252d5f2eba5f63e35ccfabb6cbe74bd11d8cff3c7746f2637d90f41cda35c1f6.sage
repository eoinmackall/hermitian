import json
M = Matrix(ZZ, [[0,4,4],[4,16,0],[4,0,32]])
U = Matrix(ZZ, [[1,0,0],[0,1,0],[-8,-1,1]])
V = Matrix(ZZ, [[0,1,4],[0,0,-1],[1,0,1]])
D = Matrix(ZZ, [[4,0,0],[0,4,0],[0,0,48]])
assert U.det() == 1
assert V.det() == -1
assert U*M == Matrix(ZZ, [[0,4,4],[4,16,0],[0,-48,0]])
assert U*M*V == D
assert D.smith_form()[0] == D
result = {'U_det': int(U.det()), 'V_det': int(V.det()), 'UM': [[int(x) for x in row] for row in U*M], 'UMV': [[int(x) for x in row] for row in U*M*V]}
print('RESULT: ' + json.dumps(result, sort_keys=True))