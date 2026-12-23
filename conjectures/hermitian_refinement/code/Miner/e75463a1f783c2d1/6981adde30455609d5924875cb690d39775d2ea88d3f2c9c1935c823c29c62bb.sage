import sage.all as sage
import json
ZZ = sage.ZZ
params = [(1,0),(0,1),(1,1),(1,2),(1,3),(2,1)]
index = {'f':0}
for j in range(6):
    for k in range(3):
        index[(j,k)] = 1+3*j+k
n = 19

def component_vector(j,k):
    k = k % 4
    if k < 3:
        v = [0]*n
        v[index[(j,k)]] = 1
        return v
    v = [0]*n
    v[0] = 1
    for kk in range(3):
        v[index[(j,kk)]] = -1
    return v

def shift_matrix(deltas):
    cols = []
    fcol = [0]*n
    fcol[0] = 1
    cols.append(fcol)
    for j in range(6):
        for k in range(3):
            cols.append(component_vector(j,k+deltas[j]))
    return sage.Matrix(ZZ,n,n,lambda i,j: cols[j][i])

def bm(rows):
    nr = sum(row[0].nrows() for row in rows)
    nc = sum(Mb.ncols() for Mb in rows[0])
    M = sage.zero_matrix(ZZ,nr,nc)
    ri = 0
    for row in rows:
        ci = 0
        assert len(row) == len(rows[0])
        for Mb in row:
            M[ri:ri+Mb.nrows(),ci:ci+Mb.ncols()] = Mb
            ci += Mb.ncols()
        ri += row[0].nrows()
    return M

def cohomology(dA,dB):
    # a and b are the translations by p and 2q respectively.
    A = shift_matrix(dA)
    B = shift_matrix(dB)
    I = sage.identity_matrix(ZZ,n)
    assert A**4 == I and B**2 == I and A*B == B*A
    x = A-I
    y = B-I
    N1 = I+A+A**2+A**3
    N2 = I+B
    z = sage.zero_matrix(ZZ,n,n)
    # Cohomology of the tensor product of the standard C4 and C2
    # resolutions: d0=[x;y], d1=[N1,0; -y,x; 0,N2].
    D = bm([[N1,z],[-y,x],[z,N2]])
    B1 = bm([[x],[y]])
    assert D*B1 == sage.zero_matrix(ZZ,3*n,n)
    K = D.right_kernel_matrix().transpose()
    r = K.ncols()
    assert D*K == sage.zero_matrix(ZZ,3*n,r)
    assert r == B1.rank(), (r,B1.rank())
    coords = []
    for j in range(n):
        bcol = B1[:,j]
        zz = K.solve_right(bcol)
        assert K*zz == bcol
        coords.append(zz)
    Rel = sage.Matrix(ZZ,r,n,lambda i,j: coords[j][i,0])
    S = Rel.smith_form()[0]
    diag = [int(abs(S[i,i])) for i in range(min(S.nrows(),S.ncols()))]
    assert len(diag) == r and all(d != 0 for d in diag), diag
    invariants = sorted(d for d in diag if d != 1)
    order = 1
    for d in diag:
        order *= d
    torsion_dim = sum(d%2 == 0 for d in diag)
    # These assertions check the claimed cohomology group itself.
    assert invariants == [2,4,4,4], (dA,dB,diag)
    assert order == 128 and torsion_dim == 4
    return diag

def add(x,y):
    return ((x[0]+y[0])%4,(x[1]+y[1])%4)

def generated_size(p,q):
    G = {(0,0)}
    changed = True
    while changed:
        changed = False
        for xx in list(G):
            for yy in (p,q):
                zz = add(xx,yy)
                if zz not in G:
                    G.add(zz)
                    changed = True
    return len(G)

els = [(a,b) for a in range(4) for b in range(4)]
bases = [(p,q) for p in els for q in els if generated_size(p,q) == 16]
assert len(bases) == 96
cache = {}
bases_tested = 0
for sign in (1,-1):
    for p,q in bases:
        # phi_j(p) and phi_j(2q), with all six phi_j simultaneously negated
        # when sign=-1 to cover the remaining ambiguity in lemma 0dd123.
        dA = tuple(sign*(alpha*p[0]+beta*p[1])%4 for alpha,beta in params)
        dB = tuple(2*sign*(alpha*q[0]+beta*q[1])%4 for alpha,beta in params)
        key = (sign,dA,dB)
        if key not in cache:
            cache[key] = cohomology(list(dA),list(dB))
        bases_tested += 1
assert bases_tested == 192
assert len(set(tuple(v) for v in cache.values())) == 1
expected = [1]*12+[2,4,4,4]
assert all(v == expected for v in cache.values())
result = {'ordered_generating_pairs_tested': int(bases_tested),
          'distinct_shift_matrices_computed': int(len(cache)),
          'smith_diagonal': [int(d) for d in expected],
          'conclusion': '(Z/4Z)^3 + Z/2Z for every case'}
print('RESULT: ' + json.dumps(result, sort_keys=True))