from sage.all import *
import json

G_U = matrix(ZZ, [[0, 4], [4, 32]])
G_A = matrix(ZZ, [[0, 8], [8, 0]])
G_B = matrix(ZZ, [[0, 1], [1, 0]])
G = block_diagonal_matrix([G_U, G_A, G_B])
assert G.is_symmetric()
assert all(G[i, i] % 2 == 0 for i in range(6))
assert G_U.det() < 0 and G_A.det() < 0 and G_B.det() < 0

def dot(u, v):
    return u.dot_product(v)

f = vector(ZZ, [1, 0, 0, 0, 0, 0])
Hp = vector(ZZ, [0, 1, 0, 0, 0, 0])
z = vector(ZZ, [0, 1, 1, 0, 0, 0])

M = matrix(ZZ, [[f[i], Hp[i]] for i in range(6)])
minors = []
for i in range(6):
    for j in range(i+1, 6):
        minors.append(M[i,0]*M[j,1] - M[j,0]*M[i,1])
assert gcd(minors) == 1
assert dot(f, G*f) == 0
assert dot(Hp, G*Hp) == 32
row_f = G*f
assert gcd([abs(int(x)) for x in row_f]) == 4
assert dot(f, G*Hp) == 4

row_z = G*z
assert all(int(x) % 4 == 0 for x in row_z)
z2 = dot(z, G*z)
assert z2 % 8 == 0
assert dot(z, G*f) % 8 == 4

for base in (z, z+f):
    for a in range(2):
        for b in range(2):
            diff = base - a*f - b*Hp
            assert any(int(c) % 2 == 1 for c in diff)

y = z + f + Hp
assert dot(y, G*y) % 8 == 0
assert dot(y, G*f) % 8 == 0
assert (z2 // 8) * 8 == z2
w0 = z - Hp - (z2 // 8)*f
row_w0 = G*w0
assert all(int(x) % 8 == 0 for x in row_w0)

result = {
    "ok": True,
    "G": [[int(G[i,j]) for j in range(6)] for i in range(6)],
    "z2": int(z2),
    "y2": int(dot(y, G*y)),
    "y_dot_f": int(dot(y, G*f)),
    "w0_row": [int(x) for x in row_w0],
}
print("RESULT: " + json.dumps(result, sort_keys=True))