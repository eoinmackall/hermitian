import json
G = Matrix(ZZ, [[0,4,0,0,0,0],[4,-4,0,0,0,0],[0,0,-4,0,0,-2],[0,0,0,-4,0,-2],[0,0,0,0,4,2],[0,0,-2,-2,2,0]])
U = Matrix(ZZ, [[1,0,0,0,0,1],[0,1,0,0,1,0],[0,1,-1,0,1,0],[0,0,-1,1,0,0],[0,0,-1,0,1,0],[-1,0,0,0,0,0]])
V = Matrix(ZZ, [[0,0,1,0,-1,-1],[0,0,0,0,0,-1],[-1,1,-2,1,1,-2],[-1,1,-2,0,1,-2],[-1,2,-4,1,2,-2],[2,-3,6,-2,-2,4]])
D = Matrix(ZZ, [[2,0,0,0,0,0],[0,2,0,0,0,0],[0,0,4,0,0,0],[0,0,0,4,0,0],[0,0,0,0,4,0],[0,0,0,0,0,4]])
assert U*G*V == D
assert U.det() == -1 and V.det() == 1
assert G.det() == -1024
assert [D[i,i] for i in range(6)] == [2,2,4,4,4,4]
print('Exact certificate verified: U*G*V=D, det(U)=-1, det(V)=1, det(G)=-1024.')
print('RESULT: ' + json.dumps({'verified': True, 'diagonal': [int(D[i,i]) for i in range(6)]}, sort_keys=True))