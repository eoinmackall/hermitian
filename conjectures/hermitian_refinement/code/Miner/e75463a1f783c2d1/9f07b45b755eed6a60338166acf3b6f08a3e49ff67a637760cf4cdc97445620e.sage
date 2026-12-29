import json
L = Matrix(ZZ, [
    [0,8,0,0,0,0], [8,0,0,0,0,0],
    [0,0,0,4,0,0], [0,0,4,0,0,0],
    [0,0,0,0,0,2], [0,0,0,0,2,0],
])
# Columns are u=c-4a, v=d-2a, e, g in the basis (c,d,a,b,e,g).
P = Matrix(ZZ, [
    [1,0,0,0], [0,1,0,0], [-4,-2,0,0],
    [0,0,0,0], [0,0,1,0], [0,0,0,1],
])
G = P.T*L*P
assert G == Matrix(ZZ, [[0,8,0,0],[8,0,0,0],[0,0,0,2],[0,0,2,0]])
assert int(G.det()) == 256
S = G.smith_form()[0] if isinstance(G.smith_form(), tuple) else G.smith_form()
assert list(S.diagonal()) == [2,2,8,8]
I = Matrix(QQ,4,4,[1,0,0,0,0,1,0,0,0,0,1,0,0,0,0,1])
D = G.inverse()
assert D == Matrix(QQ, [[0,1/8,0,0],[1/8,0,0,0],[0,0,0,1/2],[0,0,1/2,0]])
assert D*G == I and G*D == I
# Columns are the dual vectors v/8,u/8,g/2,e/2 in (u,v,e,g) coordinates.
Q = Matrix(QQ,4,4,[0,1/8,0,0,1/8,0,0,0,0,0,0,1/2,0,0,1/2,0])
assert G*Q == I
v = Matrix(QQ,4,1,[0,1,0,0])
q = v/8
for k in range(1,8):
    assert (k*q)[1] not in ZZ
assert 8*q == v
result = {'det_G': int(G.det()), 'smith_diagonal': [int(z) for z in S.diagonal()], 'claimed_vector_exact_order': int(8)}
print('RESULT: '+json.dumps(result,sort_keys=True))