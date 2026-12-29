import json
from sage.all import QQ, ZZ, matrix, vector

# Ambient coordinates: S (6), z (6), w (8), u (5).
diag_entries = [-2]*6 + [-1]*6 + [-1]*8 + [-2]*5
B0 = matrix(QQ, 25, 25, lambda i,j: diag_entries[i] if i == j else 0)

def ambient(s=None, z=None, w=None, u=None):
    x = vector(QQ, [0]*25)
    for block, inds, vec in [
        (0, range(0,6), s), (1, range(6,12), z),
        (2, range(12,20), w), (3, range(20,25), u)]:
        if vec is not None:
            for i, value in enumerate(vec):
                x[list(inds)[i]] = QQ(value)
    return x

def basis_vec(block, i, value=QQ(1)):
    x = vector(QQ, [0]*25)
    offsets = {'S':0, 'z':6, 'w':12, 'u':20}
    x[offsets[block]+i-1] = QQ(value)
    return x

# Basis (a_1,...,a_5,b,c_1,...,c_7,u_1,...,u_5) of T.
tcolumns = []
for i in range(1,6):
    tcolumns.append(basis_vec('z',i) + basis_vec('z',6))
tcolumns.append(2*basis_vec('z',6))
for i in range(1,8):
    tcolumns.append(basis_vec('w',i) - basis_vec('w',8))
for k in range(1,6):
    tcolumns.append(basis_vec('u',k))
assert len(tcolumns) == 18
Tmat = matrix(QQ, 25, 18, lambda i,j: tcolumns[j][i])
B = Tmat.transpose()*B0*Tmat

# The 6 x 18 matrix F in Miner/8b60b67f4ec6d066/05e816.
Fcols = [
    [1,0,0,0,0,0], [1,0,1,0,0,0], [0,1,0,0,0,0],
    [0,1,1,0,0,0], [0,0,1,0,0,0], [0,0,0,0,0,0],
    [1,1,1,0,0,0], [0,1,1,0,0,0], [1,0,1,0,0,0],
    [0,0,1,0,0,0], [1,1,0,0,0,0], [0,1,0,0,0,0],
    [1,0,0,0,0,0], [1,0,0,0,0,0], [0,1,0,0,0,0],
    [0,0,1,0,0,0], [0,0,0,1,0,0], [0,0,0,0,1,0]
]
F = matrix(ZZ, 6, 18, lambda i,j: Fcols[j][i])
FQQ = matrix(QQ, F)

# N_f basis: six vectors (2e_i;0) and eighteen vectors (F_j;t_j).
S2cols = [2*basis_vec('S',i) for i in range(1,7)]
S2mat = matrix(QQ, 25, 6, lambda i,j: S2cols[j][i])
Femb = matrix(QQ, 25, 18, lambda i,j: FQQ[i,j] if i < 6 else 0)
graphmat = Femb + Tmat
Nmat = matrix(QQ, 25, 24, lambda i,j: S2mat[i,j] if j < 6 else graphmat[i,j-6])
assert Nmat.nrows() == 25 and Nmat.ncols() == 24
G = Nmat.transpose()*B0*Nmat
Gexpected = matrix(QQ, 24, 24, lambda i,j:
    (-8 if i==j else 0) if i<6 and j<6 else
    (-4*FQQ[i,j-6]) if i<6 and j>=6 else
    (-4*FQQ[j,i-6]) if i>=6 and j<6 else
    (B-2*FQQ.transpose()*FQQ)[i-6,j-6])
assert G == Gexpected

# Check directly from the displayed formula that column j of F is f(t_j) mod 2.
for j, tj in enumerate(tcolumns):
    z = tj[6:12]
    w = tj[12:20]
    u = tj[20:25]
    F1 = z[0] + z[1] + w[1] + w[3] + w[5] + w[7] + u[0]
    F2 = z[2] + z[3] + w[2] + w[3] + w[6] + w[7] + u[1]
    F3 = z[1] + z[3] + z[4] + w[4] + w[5] + w[6] + w[7] + u[2]
    image_mod_2 = [int(F1) % 2, int(F2) % 2, int(F3) % 2,
                   int(u[3]) % 2, int(u[4]) % 2, 0]
    assert image_mod_2 == Fcols[j]

# Verify the Smith normal form stated in lemma 05e816.
GZ = matrix(ZZ, 24, 24, lambda i,j: int(G[i,j]))
GSNF = GZ.smith_form()[0]
expected_d = [1]*10 + [2]*2 + [4]*10 + [8]*2
assert [GSNF[i,i] for i in range(24)] == expected_d
assert all(GSNF[i,j] == 0 for i in range(24) for j in range(24) if i != j)

one8ambient = sum((basis_vec('w',l) for l in range(1,9)), vector(QQ,[0]*25))
omega = {l: basis_vec('w',l) - one8ambient/8 for l in range(1,9)}
zero6 = vector(QQ, [0]*6)
zero8 = vector(QQ, [0]*8)
zero5 = vector(QQ, [0]*5)
zeroS = vector(QQ, [0]*6)

def make_gen(kind, index=None):
    if kind == 'delta1':
        return ambient(z=basis_vec('z',1)[6:12])
    if kind == 'delta2':
        return ambient(z=vector(QQ, [QQ(1)/2]*6))
    if kind == 'alpha':
        return ambient(w=omega[1][12:20])
    if kind == 'h':
        return ambient(s=basis_vec('S',index)[0:6]/2)
    if kind == 'gamma':
        return ambient(s=basis_vec('S',6)[0:6]/4)
    if kind == 'eta':
        return ambient(u=basis_vec('u',index)[20:25]/2)
    if kind == 'xi':
        Ks = {1:[1,2], 2:[3,4], 3:[2,4,5], 4:[], 5:[]}
        Ls = {1:[1,3,5,7], 2:[1,2,5,6], 3:[1,2,3,4], 4:[], 5:[]}
        z = sum((basis_vec('z',k) for k in Ks[index]), vector(QQ,[0]*25))*(-QQ(1)/2)
        w = sum((omega[l] for l in Ls[index]), vector(QQ,[0]*25))*(-QQ(1)/2)
        # Extract the appropriate summands and add the S and u parts.
        s = basis_vec('S',index)[0:6]/4
        u = -basis_vec('u',index)[20:25]/4
        return ambient(s=s, z=z[6:12], w=w[12:20], u=u)
    raise ValueError(kind)

specs = [('delta1',None),('delta2',None),('alpha',None)]
specs += [('h',i) for i in range(1,6)] + [('gamma',None)]
specs += [('eta',k) for k in range(1,6)] + [('xi',i) for i in range(1,6)]
names = ['delta_1','delta_2','alpha'] + [f'h_{i}' for i in range(1,6)] + ['gamma'] + [f'eta_{k}' for k in range(1,6)] + [f'xi_{i}' for i in range(1,6)]
genvecs = [make_gen(k,i) for k,i in specs]
coords = [Nmat.transpose()*B0*x for x in genvecs]
assert all(all(c[i] in ZZ for i in range(24)) for c in coords)
coordsZZ = [matrix(ZZ,24,1,[int(c[i]) for i in range(24)]) for c in coords]

# In Z^24/G Z^24, the listed classes generate iff these columns have SNF I_24.
C = matrix(ZZ, 24, 24 + len(coordsZZ), lambda i,j:
    int(G[i,j]) if j < 24 else int(coordsZZ[j-24][i,0]))
CSNF = C.smith_form()[0]
assert all(CSNF[i,i] == 1 for i in range(24))
assert all(CSNF[i,j] == 0 for i in range(24) for j in range(C.ncols()) if i != j)
# Independently check determinant order and that every generator has integral dual coordinates.
det_abs = abs(int(G.det()))
assert det_abs == 2**28
result = {
    'snf_G': [int(GSNF[i,i]) for i in range(24)],
    'snf_augmented_diagonal': [int(CSNF[i,i]) for i in range(24)],
    'generator_count': len(specs),
    'det_abs': det_abs,
    'all_dual_coordinates_integral': True
}
print('RESULT: ' + json.dumps(result, sort_keys=True))