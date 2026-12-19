import json
import sympy as sp
A = sp.Matrix([[4,6,0,0],[6,4,6,4],[0,6,4,0],[0,4,0,0]])
P = sp.Matrix([[1,0,1],[0,-1,-3],[-1,0,1],[0,1,0]])
B = P.T*A*P
assert B == sp.Matrix([[8,0,0],[0,-4,-12],[0,-12,-28]])
C = B.applyfunc(lambda x: x//2)
assert C == sp.Matrix([[4,0,0],[0,-2,-6],[0,-6,-14]])
U = sp.Matrix([[0,-1,0],[1,0,0],[0,-3,1]])
V = sp.Matrix([[0,1,0],[1,0,-3],[0,0,1]])
assert abs(U.det()) == 1 and abs(V.det()) == 1
assert U*C*V == sp.diag(2,4,4)
assert B.det() == -256 and C.det() == -32
result = {'B': [[int(x) for x in row] for row in B.tolist()], 'C': [[int(x) for x in row] for row in C.tolist()], 'U': [[int(x) for x in row] for row in U.tolist()], 'V': [[int(x) for x in row] for row in V.tolist()], 'UCV': [[int(x) for x in row] for row in (U*C*V).tolist()], 'detB': int(B.det()), 'detC': int(C.det())}
print('RESULT: ' + json.dumps(result, sort_keys=True))
