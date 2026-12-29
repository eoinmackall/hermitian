import json

I2 = Matrix(ZZ, [[1,0],[0,1]])
S = Matrix(ZZ, [[0,1],[1,0]])
J = Matrix(ZZ, [[0,-1],[1,0]])
XA = Matrix(ZZ, [[0,-1,0,0],[1,0,0,0],[0,0,0,-1],[0,0,1,0]])
YA = Matrix(ZZ, [[0,0,1,0],[0,0,0,1],[1,0,0,0],[0,1,0,0]])
XB = -I2
YB = S
XC = S
YC = -S

def block_diag_blocks(blocks):
    total = sum(B.nrows() for B in blocks)
    M = Matrix(ZZ, total, total)
    offset = 0
    for B in blocks:
        n = B.nrows()
        for i in range(n):
            for j in range(n):
                M[offset+i, offset+j] = B[i,j]
        offset += n
    return M

X = block_diag_blocks([XA, XA, XB, XB, XC, XC])
Y = block_diag_blocks([YA, YA, YB, YB, YC, YC])
I = Matrix.identity(ZZ, 16)
assert X^4 == I and Y^2 == I and X*Y == Y*X
assert X.transpose()*X == I and Y.transpose()*Y == I
for M in [X,Y]:
    for j in range(16):
        rows = [i for i in range(16) if M[i,j] != 0]
        assert len(rows) == 1
        assert M[rows[0],j] in [1,-1]

def element(a,b):
    return (X^a)*(Y^b)

def underlying_perm(M):
    p = []
    for j in range(16):
        rows = [i for i in range(16) if M[i,j] != 0]
        assert len(rows) == 1
        p.append(rows[0])
    return p

perms = {(a,b): underlying_perm(element(a,b)) for a in range(4) for b in range(2)}
def compose(p,q):
    return [p[q[j]] for j in range(16)]

def perm_power(p,n):
    r = list(range(16))
    for _ in range(n):
        r = compose(p,r)
    return r

for a in range(4):
    for b in range(2):
        pa = perm_power(perms[(1,0)],a)
        pb = perm_power(perms[(0,1)],b)
        assert perms[(a,b)] == compose(pa,pb)

seen = set()
orbits = []
for i in range(16):
    if i in seen:
        continue
    orbit = set()
    for p in perms.values():
        orbit.add(p[i])
    seen |= orbit
    stab = []
    for (a,b),p in sorted(perms.items()):
        if p[i] == i:
            stab.append((a,b))
    orbits.append({'size':len(orbit),'stabilizer':stab})

A_stab = [(0,0),(2,0)]
B_stab = [(0,0),(1,0),(2,0),(3,0)]
C_stab = [(0,0),(1,1),(2,0),(3,1)]
assert sorted([o['size'] for o in orbits]) == [2,2,2,2,4,4]
assert sum(o['size']==4 and o['stabilizer']==A_stab for o in orbits) == 2
assert sum(o['size']==2 and o['stabilizer']==B_stab for o in orbits) == 2
assert sum(o['size']==2 and o['stabilizer']==C_stab for o in orbits) == 2

assert element(0,0) == I
assert all(element(a,b) != I for a in range(4) for b in range(2) if (a,b)!=(0,0))

def fixed_rank(M):
    return 16 - (M-I).rank()

ranks = [
    16 - block_matrix([[X-I],[Y-I]]).rank(),
    fixed_rank(X),
    fixed_rank(X*Y),
    fixed_rank(X^2),
    fixed_rank(Y),
    fixed_rank(X^2*Y),
]
ranks = [int(r) for r in ranks]
assert ranks == [0,2,2,8,8,8]

orbits.sort(key=lambda d: (d['size'], d['stabilizer']))
result = {'ranks': ranks, 'orbits': orbits, 'faithful': True}
print('RESULT: ' + json.dumps(result, sort_keys=True))