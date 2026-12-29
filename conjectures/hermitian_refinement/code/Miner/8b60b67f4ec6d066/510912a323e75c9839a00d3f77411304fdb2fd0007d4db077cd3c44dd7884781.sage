import json
from itertools import product

# Coordinates in the 24-dimensional span:
# (s_1,...,s_6,z_1,...,z_6,p_1,...,p_7,u_1,...,u_5),
# where w = sum_{i=1}^7 p_i (e_i-e_8).
n = 24

def vec(s=None, z=None, p=None, u=None):
    v = [QQ(0)] * n
    for off, a in [(0, s), (6, z), (12, p), (19, u)]:
        if a is not None:
            for i, x in enumerate(a):
                v[off+i] = QQ(x)
    return v

def wcoords(p):
    # p has seven entries; w is the corresponding eight-vector.
    return list(p) + [-sum((QQ(x) for x in p), QQ(0))]

def dot(v, w):
    s, sp = v[0:6], w[0:6]
    z, zp = v[6:12], w[6:12]
    p, pp = v[12:19], w[12:19]
    u, up = v[19:24], w[19:24]
    ww = sum((QQ(a)*QQ(b) for a, b in zip(wcoords(p), wcoords(pp))), QQ(0))
    return (-2*sum((QQ(a)*QQ(b) for a, b in zip(s, sp)), QQ(0))
            -sum((QQ(a)*QQ(b) for a, b in zip(z, zp)), QQ(0))
            -ww
            -2*sum((QQ(a)*QQ(b) for a, b in zip(u, up)), QQ(0)))

def add(*vs):
    return [sum((v[i] for v in vs), QQ(0)) for i in range(n)]

def mul(c, v):
    return [QQ(c)*x for x in v]

# Basis of T: D_6 roots e_i-e_6 (i<=5), e_5+e_6;
# A_7 roots e_i-e_8 (i<=7), now coordinate vectors in p; and five u-vectors.
tbasis = []
for i in range(5):
    tbasis.append(vec(z=[1 if j == i else (-1 if j == 5 else 0) for j in range(6)]))
tbasis.append(vec(z=[1 if j in (4, 5) else 0 for j in range(6)]))
for i in range(7):
    tbasis.append(vec(p=[1 if j == i else 0 for j in range(7)]))
for j in range(5):
    tbasis.append(vec(u=[1 if k == j else 0 for k in range(5)]))
assert len(tbasis) == 18

# f(t), regarded as an element of S.  The actual w-coordinates are recovered from p.
def fvec(t):
    z = t[6:12]
    p = t[12:19]
    w = wcoords(p)
    u = t[19:24]
    vals = [z[0]+z[1]+w[1]+w[3]+w[5]+w[7]+u[0],
            z[2]+z[3]+w[2]+w[3]+w[6]+w[7]+u[1],
            z[1]+z[3]+z[4]+w[4]+w[5]+w[6]+w[7]+u[2],
            u[3], u[4], QQ(0)]
    return vec(s=vals)

# A basis of N_f: 2S and the graph lifts (f(t),t).
nf = []
for i in range(6):
    nf.append(vec(s=[2 if j == i else 0 for j in range(6)]))
for t in tbasis:
    nf.append(add(fvec(t), t))
assert len(nf) == 24
NB = matrix(QQ, nf)
assert NB.rank() == 24
NG = matrix(QQ, [[dot(a, b) for b in nf] for a in nf])
assert all(NG[i, j] in ZZ for i in range(24) for j in range(24))
assert all(int(NG[i, i]) % 2 == 0 for i in range(24))
NIZ = matrix(ZZ, [[int(NG[i, j]) for i in range(24)] for j in range(24)])
assert abs(NIZ.det()) == 2**28

# Ambient representatives of h_i, delta_1, alpha, and xi_i.
def h(i):
    return vec(s=[QQ(1)/2 if j == i else 0 for j in range(6)])

def omega(l):
    return [QQ(1 if j == l else 0)-QQ(1)/8 for j in range(8)]

def from_w(w):
    # Every w occurring below has coordinate sum zero.
    assert sum((QQ(x) for x in w), QQ(0)) == 0
    return w[0:7]

delta = vec(z=[1 if j == 0 else 0 for j in range(6)])
alpha = vec(p=from_w(omega(0)))
Ksets = [[0, 1], [2, 3], [1, 3, 4], [], []]
Lsets = [[0, 2, 4, 6], [0, 1, 4, 5], [0, 1, 2, 3], [], []]

def xi(i):
    s = [QQ(1)/4 if j == i else 0 for j in range(6)]
    z = [QQ(0)]*6
    w = [QQ(0)]*8
    u = [QQ(0)]*5
    for k in Ksets[i]:
        z[k] -= QQ(1)/2
    for l in Lsets[i]:
        om = omega(l)
        for j in range(8):
            w[j] -= om[j]/2
    u[i] = -QQ(1)/4
    return vec(s=s, z=z, p=from_w(w), u=u)

E = [add(mul(2, h(0)), mul(2, h(i))) for i in range(1, 5)]
aa = []
for c in range(1, 6):
    Sc = [j for j in range(1, 6) if j != c]
    r = [QQ(0)]*n
    for j in Sc:
        r = add(r, mul(2, h(j-1)))
    for k in Sc:
        r = add(r, mul(2, xi(k-1)))
    if c in (4, 5):
        r = add(r, mul(4, alpha))
    if c != 3:
        r = add(r, delta)
    aa.append(r)
Kgens = E + [add(aa[0], aa[i]) for i in range(1, 4)]
assert len(Kgens) == 7

# The generators are dual to N_f, and q vanishes on K: generator norms are even
# and all associated bilinear pairings are integral.
gens = nf + Kgens
for v in gens:
    assert all(dot(v, w) in ZZ for w in nf)
for v in Kgens:
    assert dot(v, v) in 2*ZZ
for i in range(len(Kgens)):
    for j in range(i+1, len(Kgens)):
        assert dot(Kgens[i], Kgens[j]) in ZZ

# Exact row basis of N_K in the prescribed normalization.  Scale by 16 and use
# Sage's integral Hermite normal form; discard zero rows and scale back.
scaled = [mul(16, v) for v in gens]
assert all(x in ZZ for v in scaled for x in v)
GS = matrix(ZZ, [list(map(int, v)) for v in scaled])
HS = GS.hermite_form()
rows = [i for i in range(HS.nrows()) if any(HS[i, j] != 0 for j in range(n))]
assert len(rows) == 24
H = HS.matrix_from_rows(rows)
B = H/16
assert B.rank() == 24
# Every original scaled generator is an integral combination of the HNF rows.
for v in scaled:
    sol = H.solve_left(vector(ZZ, list(map(int, v))))
    assert all(x in ZZ for x in sol)
BK = matrix(QQ, [[dot(B[i], B[j]) for j in range(24)] for i in range(24)])
assert all(BK[i, j] in ZZ for i in range(24) for j in range(24))
assert all(int(BK[i, i]) % 2 == 0 for i in range(24))
assert abs(BK.det()) == 2**14
BIZ = matrix(ZZ, [[int(BK[i, j]) for j in range(24)] for i in range(24)])

# Smith normal form of the Gram matrix, with integral transformations.
DD, U, V = BIZ.smith_form(transformation=True)
assert U*BIZ*V == DD
snf = [int(DD[i, i]) for i in range(24)]
expected = [1]*16 + [2]*4 + [4]*2 + [8]*2
assert snf == expected
# For dual-basis coordinates c, q(c)=c M^{-1} c^T.  With U M V=D and z=cV,
# q(z)=z R z^T for R=D^{-1} U V^{-T}.
R = DD.inverse()*U*V.inverse().transpose()
assert R == R.transpose()

# Explicit images in the eight nontrivial Smith coordinates (positions 17..24).
images = [
    [0, 0, 0, 1, 0, 0, 4, 4],
    [0, 0, 1, 1, 0, 0, 0, 4],
    [1, 0, 0, 0, 0, 0, 4, 0],
    [1, 1, 0, 0, 0, 0, 4, 0],
    [1, 0, 0, 1, 1, 1, 6, 6],
    [1, 1, 0, 1, 1, 2, 0, 4],
    [0, 0, 0, 0, 0, 0, 0, 1],
    [0, 0, 0, 0, 0, 1, 5, 6]
]
src_orders = [2, 2, 2, 2, 4, 4, 8, 8]
tgt_orders = [2, 2, 2, 2, 4, 4, 8, 8]
# Check the generator-order relations, so extension by linearity is well-defined.
for j in range(8):
    m = src_orders[j]
    for k in range(8):
        assert (m*images[j][k]) % tgt_orders[k] == 0

Rf = [[QQ(R[16+i, 16+j]) for j in range(8)] for i in range(8)]

def modqq(x, m):
    return x-m*floor(x/m)

def qelem(ns):
    val = QQ(0)
    for i in range(8):
        val += ns[i]*ns[i]*Rf[i][i]
        for j in range(i+1, 8):
            val += 2*ns[i]*ns[j]*Rf[i][j]
    return modqq(val, QQ(2))

def qzero_mod(X):
    x1, x2, x3, x4, aa, bb, c, cp = X
    val = QQ(x1*x2+x3*x4)-QQ(aa*bb)/2-QQ(c*c)/8+QQ(cp*cp)/8
    return modqq(val, QQ(2))

seen = set()
checked = 0
for X in product(*[range(d) for d in src_orders]):
    ns = tuple(sum(X[j]*images[j][i] for j in range(8)) % tgt_orders[i] for i in range(8))
    assert ns not in seen
    seen.add(ns)
    assert qelem(ns) == qzero_mod(X)
    checked += 1
assert checked == 2**14 and len(seen) == 2**14
print('RESULT: ' + json.dumps({'snf': [int(x) for x in snf], 'assignment': [[int(x) for x in row] for row in images], 'elements_checked': int(checked), 'distinct_images': int(len(seen)), 'hnf_rows': int(len(rows))}, sort_keys=True))