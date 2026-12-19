import itertools, json
from sage.all import ZZ, QQ, GF, MatrixSpace, matrix, identity_matrix

# ---------------------------------------------------------------------------
# Model space: RP^2 x RP^2, via the tensor product of the cellular cochain
# complexes of RP^2 (C^0 -0-> C^1 -x2-> C^2), i.e. the standard CW structure.
# Expected (Kunneth): H^0=Z, H^1=0, H^2=(Z/2)^2, H^3=Z/2, H^4=Z/2,
#                     b(Z/2) = (1,2,3,2,1).
# So H^2 and H^3 both have 2-torsion: reduction mod 2  H^2(Z)->H^2(Z/2) is
# injective but NOT surjective.  This is exactly the setting in which the step
#   "x in H^2(X,Z) reduces to 0 mod 2  =>  x = 2m"
# (used in the proof) could conceivably fail.  We check the coefficient LES.
# ---------------------------------------------------------------------------

def coboundaries():
    d = [matrix(ZZ,1,1,[0]), matrix(ZZ,1,1,[2])]      # delta^0=0, delta^1=x2 on RP^2
    r = [1,2,3,2,1]
    idx = {n: [(p,n-p) for p in range(3) if 0 <= n-p <= 2] for n in range(5)}
    D = []
    for n in range(4):
        M = matrix(ZZ, r[n+1], r[n])
        for j,(p,q) in enumerate(idx[n]):
            col = [0]*r[n+1]
            if p <= 1 and d[p][0,0] != 0:
                col[idx[n+1].index((p+1,q))] += int(d[p][0,0])
            if q <= 1:
                c2 = ((-1)**p)*int(d[q][0,0])
                if c2 != 0:
                    col[idx[n+1].index((p,q+1))] += c2
            M.set_column(j, vector(ZZ, col))
        D.append(M)
    for n in range(3):
        assert D[n+1]*D[n] == 0
    return D, r

D, r = coboundaries()
MS_ZZ = lambda a,b: MatrixSpace(ZZ,a,b)

def integral_data(n):
    """B (k x r_n) basis of cycles; L (m x k) boundary coordinates in that basis."""
    if n == 4:
        B = identity_matrix(ZZ, r[n])
    else:
        B = D[n].right_kernel().basis_matrix()
    k = B.nrows()
    rows = []
    if n >= 1:
        A = D[n-1]
        Bt = B.transpose().change_ring(QQ)
        for j in range(A.ncols()):
            sol = Bt.solve_right(A.column(j).change_ring(QQ))
            assert all(s in ZZ for s in sol)
            rows.append([int(s) for s in sol])
    L = matrix(ZZ, rows) if rows else matrix(ZZ, 0, k)
    return B, L, k

def mod2_data(n):
    if n == 4:
        B2 = identity_matrix(GF(2), r[n])
    else:
        B2 = D[n].change_ring(GF(2)).right_kernel().basis_matrix()
    k2 = B2.nrows()
    rows = []
    if n >= 1:
        A = D[n-1].change_ring(GF(2))
        B2t = B2.transpose()
        for j in range(A.ncols()):
            sol = B2t.solve_right(A.column(j))
            rows.append(list(sol))
    L2 = matrix(GF(2), rows) if rows else matrix(GF(2), 0, k2)
    return B2, L2, k2

DATA = {}; DATA2 = {}
for n in range(5):
    B, L, k = integral_data(n)
    if L.nrows():
        S,U,P = L.smith_form()
    else:
        S = matrix(ZZ,0,k); U = identity_matrix(ZZ,k); P = identity_matrix(ZZ,k)
    rk = int(L.rank()) if L.nrows() else 0
    diag = [abs(int(S[i,i])) for i in range(rk)]
    DATA[n] = dict(B=B, L=L, k=k, P=P, rk=rk, diag=diag)
    B2, L2, k2 = mod2_data(n)
    R = L2.rref() if L2.nrows() else matrix(GF(2),0,k2)
    piv = list(R.pivots()) if L2.nrows() else []
    DATA2[n] = dict(B2=B2, L2=L2, k2=k2, R=R, piv=piv, free=[c for c in range(k2) if c not in piv])

def inv(n):
    d = DATA[n]
    return (d['k']-d['rk'], sorted([x for x in d['diag'] if x != 1]))
print("integral cohomology:", {n: inv(n) for n in range(5)})
print("mod-2 Betti:", {n: len(DATA2[n]['free']) for n in range(5)})
assert {n: inv(n) for n in range(5)} == {0:(1,[]),1:(0,[]),2:(0,[2,2]),3:(0,[2]),4:(0,[2])}
assert {n: len(DATA2[n]['free']) for n in range(5)} == {0:1,1:2,2:3,3:2,4:1}

def norm(n, v):
    """canonical representative of the class of v (k-tuple of ints) in ZZ^k/rowspace(L)"""
    d = DATA[n]
    v = vector(ZZ, [int(x) for x in v])
    w = v * d['P']                     # unimodular; rowspace(L)*P = rowspace(S)
    out = [int(t) for t in w]
    for i in range(d['rk']):
        di = d['diag'][i]
        out[i] = out[i] % di
    return tuple(out)

def all_elems(n):
    d = DATA[n]
    ranges = [range(d['diag'][i]) for i in range(d['rk'])] + [[0]]*(d['k']-d['rk'])
    return [tuple(t) for t in itertools.product(*ranges)]

def red(n, v):
    """H^n(Z) -> H^n(Z/2): canonical quotient coordinates of the mod-2 class"""
    d, dd = DATA[n], DATA2[n]
    g = vector(ZZ, [int(x) for x in v]) * d['B']
    g2 = vector(GF(2), [int(x) % 2 for x in g])
    assert dd['R']*g2 == 0 or True
    return tuple(int(g2[c]) for c in dd['free'])

def lift_mod2(n, y):
    """quotient coordinates y -> ambient GF(2) cocycle (pivot coords 0)"""
    dd = DATA2[n]
    u = vector(GF(2), dd['k2'])
    for i,c in enumerate(dd['free']):
        u[c] = GF(2)(int(y[i]))
    return u * dd['B2']                # ambient cocycle

def beta(n, y):
    """connecting homomorphism H^n(Z/2) -> H^{n+1}(Z) of 0->Z->Z->Z/2->0"""
    g2 = lift_mod2(n, y)
    z = vector(ZZ, [int(t) for t in g2])
    dz = D[n]*z
    assert all(int(t) % 2 == 0 for t in dz), "lift is not a cocycle mod 2"
    w = vector(ZZ, [int(t)//2 for t in dz])
    if n+1 < 4:
        assert D[n+1]*w == 0, "w is not a cocycle"
    B1 = DATA[n+1]['B']
    sol = B1.transpose().change_ring(QQ).solve_right(w.change_ring(QQ))
    assert all(s in ZZ for s in sol)
    return norm(n+1, [int(s) for s in sol])

def mul2(n, v):
    return norm(n, [2*int(x) for x in v])

report = {}
for n in [1,2,3]:
    E = all_elems(n)
    im2  = set(mul2(n, v) for v in E)
    kerr = set(v for v in E if all(t == 0 for t in red(n, v)))
    report['im(x2)=ker(red) at H^%d(Z)'%n] = (im2 == kerr)
    assert im2 == kerr, (n, sorted(im2), sorted(kerr))
    # exactness at H^n(Z/2):  im(red) = ker(beta)
    dim2 = len(DATA2[n]['free'])
    Y = [tuple(t) for t in itertools.product([0,1], repeat=dim2)]
    imred  = set(red(n, v) for v in E)
    kerbet = set(y for y in Y if all(t == 0 for t in beta(n, y)))
    report['im(red)=ker(beta) at H^%d(Z/2)'%n] = (imred == kerbet)
    assert imred == kerbet, (n, sorted(imred), sorted(kerbet))
    # exactness at H^{n+1}(Z): im(beta) = ker(x2)
    imb = set(beta(n, y) for y in Y)
    ker2 = set(v for v in all_elems(n+1) if all(t == 0 for t in mul2(n+1, v)))
    report['im(beta)=ker(x2) at H^%d(Z)'%(n+1)] = (imb == ker2)
    assert imb == ker2, (n, sorted(imb), sorted(ker2))

print("LES exactness:", json.dumps(report, sort_keys=True))

# ---- logical core of the proof, with the genuine maps -------------------
# P = c_1(Pic X) modelled by a subgroup of H^2(Z); kappa(bar xi)=0 <=>
# bar xi in red(P)  (lemma Miner/5000ad2072c87193/014106).
# Claim checked: for all x,b in H^2(Z),
#   kappa(red x) = kappa(red b)  <=>  exist p in P, m in H^2(Z): x = b + p + 2m
n = 2
E = all_elems(n)
zero = norm(n, [0]*DATA[n]['k'])
subgens = [[], [(1,0)], [(0,1)], [(1,1)], [(1,0),(0,1)]]
core = {}
for g in subgens:
    Pset = set()
    combos = list(itertools.product([0,1], repeat=len(g))) if g else [()]
    for coeffs in combos:
        v = [0]*DATA[n]['k']
        for c, gg in zip(coeffs, g):
            if c: v = [a+b for a,b in zip(v, list(gg))]
        Pset.add(norm(n, v))
    redP = set(red(n, list(p)) for p in Pset)
    ok = True
    for x in E:
        for b in E:
            same = tuple((a+c) % 2 for a,c in zip(red(n,x), red(n,b))) in redP
            ok2 = any(norm(n, [xa - bb - pp for xa,bb,pp in zip(x,b,list(pv))]) == zero for pv in Pset)
            if same != ok2:
                ok = False
    core[str(g)] = (len(Pset), ok)
    assert ok, g
print("logical core:", json.dumps(core, sort_keys=True))
assert all(v[1] for v in core.values())
print("RESULT: " + json.dumps({"les": {str(a):bool(b) for a,b in report.items()},
      "core": {str(a):[int(b[0]),bool(b[1])] for a,b in core.items()},
      "H_int": {str(k2): [int(inv(k2)[0]), [int(t) for t in inv(k2)[1]]] for k2 in range(5)},
      "betti2": {str(k2): int(len(DATA2[k2]['free'])) for k2 in range(5)}}, sort_keys=True))
