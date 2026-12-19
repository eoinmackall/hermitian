import json
G = Matrix(ZZ, [[4,6,0,0],[6,4,6,4],[0,6,4,0],[0,4,0,0]])
D,U,V = G.smith_form()
Ddiag = [int(D[i,i]) for i in range(4)]
assert G.det() == -256
assert Ddiag == [2,2,8,8]
assert U*G*V == D
assert U.det().abs() == 1 and V.det().abs() == 1
print('U =', U)
print('V =', V)
print('D =', D)
print('U*G*V check:', U*G*V == D)
print('RESULT: ' + json.dumps({'det': int(G.det()), 'snf_diag': Ddiag, 'U': [[int(x) for x in U.row(i)] for i in range(4)], 'V': [[int(x) for x in V.row(i)] for i in range(4)]}, sort_keys=True))