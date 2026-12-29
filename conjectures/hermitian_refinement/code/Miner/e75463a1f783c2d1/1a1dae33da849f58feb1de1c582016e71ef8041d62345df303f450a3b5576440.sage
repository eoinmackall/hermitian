import json
G = Matrix(ZZ, [[0,4,0,0,0,0],[4,-4,0,0,0,2],[0,0,-4,0,0,-2],[0,0,0,-4,0,-2],[0,0,0,0,4,2],[0,2,-2,-2,2,0]])
D, U, V = G.smith_form(transformation=True)
print('D=', D)
print('U=', U)
print('V=', V)
print('check=', U*G*V == D, 'dets=', U.det(), V.det())
assert U*G*V == D
assert abs(U.det()) == 1 and abs(V.det()) == 1
assert list(D.diagonal()) == [2,2,4,4,4,4]
print('RESULT: ' + json.dumps({'D': [[int(x) for x in row] for row in D.rows()], 'U': [[int(x) for x in row] for row in U.rows()], 'V': [[int(x) for x in row] for row in V.rows()], 'detU': int(U.det()), 'detV': int(V.det())}, sort_keys=True))