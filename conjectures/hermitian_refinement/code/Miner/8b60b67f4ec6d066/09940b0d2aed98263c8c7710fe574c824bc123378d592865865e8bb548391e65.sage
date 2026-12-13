import json

def flat(M):
    return [M[i,j] for i in range(M.nrows()) for j in range(M.ncols())]

def strip_zero_rows(H):
    if H.nrows() == 0:
        return matrix(ZZ, 0, H.ncols())
    rows = [list(H.row(i)) for i in range(H.nrows()) if any(H[i,j] != 0 for j in range(H.ncols()))]
    return matrix(ZZ, len(rows), H.ncols(), rows)

def hnf(M):
    return strip_zero_rows(M.hermite_form())

def tau_mat(Gi, G, A):
    return Gi * A.transpose() * G

def Gi_over_ZZ(G):
    Gi = G.inverse()
    fl = flat(Gi)
    assert all(a.denominator() == 1 for a in fl), "G^{-1} not integral"
    r = G.nrows()
    return matrix(ZZ, r, r, [ZZ(a) for a in fl])

def gvec(Gi, G, A, x, y):
    r = G.nrows()
    tx = tau_mat(Gi,G,A) * x
    Ay = A * y
    return vector(ZZ, [ZZ(tx[k]*y[l] - x[k]*Ay[l]) for k in range(r) for l in range(r)])

def check_G(G, label):
    r = G.nrows(); n = r*r
    assert G == G.transpose()
    assert G.det() in (1,-1)
    Gi = Gi_over_ZZ(G)
    Eunits = []
    for i in range(r):
        for j in range(r):
            Eunits.append(matrix(ZZ, r, r, lambda k,l,ii=i,jj=j: 1 if (k==ii and l==jj) else 0))
    # tau is an involution, and G*tau(A)=A^t*G, on all matrix units
    for A in Eunits:
        assert tau_mat(Gi,G,tau_mat(Gi,G,A)) == A
        assert G*tau_mat(Gi,G,A) == A.transpose()*G
    # alpha: e_i otimes e_j -> E_ij G is a ZZ-basis of M_r(ZZ);  Trd(E_ij G)=G_ij
    cols = []
    for Eij in Eunits:
        M = Eij*G
        assert M.trace() == G[list(Eunits).index(Eij)//r, list(Eunits).index(Eij)%r]
        cols.append(flat(M))
    Amat = matrix(ZZ, n, n, cols)   # rows = alpha(e_i ox e_j) flattened
    assert abs(Amat.det()) == 1, "alpha not unimodular"
    # generators over A=E_ij, x=E_k, y=E_l
    gens = []
    for A in Eunits:
        for k in range(r):
            for l in range(r):
                x = vector(ZZ, r, [1 if t==k else 0 for t in range(r)])
                y = vector(ZZ, r, [1 if t==l else 0 for t in range(r)])
                gens.append(gvec(Gi,G,A,x,y))
    Kmat = matrix(ZZ, len(gens), n, gens)
    # phi coefficients
    Mrow = matrix(ZZ, 1, n, [ZZ(G[i,j]) for i in range(r) for j in range(r)])
    # every generator in ker phi
    assert all(Mrow*v == 0 for v in gens), "generator not in ker phi"
    # ker phi lattice: pick a +-1 entry of G
    ent = [ZZ(G[i,j]) for i in range(r) for j in range(r)]
    p = [idx for idx,a in enumerate(ent) if a in (1,-1)][0]
    rows = []
    for q in range(n):
        if q == p: continue
        w = [ZZ(0)]*n
        w[q] = ent[p]; w[p] = -ent[q]
        rows.append(list(w))
    kermat = matrix(ZZ, len(rows), n, rows) if rows else matrix(ZZ, 0, n)
    assert all(Mrow*v == 0 for v in [kermat[i] for i in range(kermat.nrows())])
    assert hnf(Kmat) == hnf(kermat), "ZZ span mismatch for " + label
    res = {"label": label, "r": int(r), "detG": int(G.det()), "ZZ_equal": True, "mod": {}}
    for m in [2,3,4,6,12]:
        mI = matrix(ZZ, n, n, lambda i,j: ZZ(m) if i==j else ZZ(0))
        L1 = hnf(Kmat.stack(mI))
        L2 = hnf(kermat.stack(mI))
        assert L1 == L2, ("mod %s mismatch for %s" % (m,label))
        res["mod"][str(m)] = True
    return res

Gs = []
Gs.append((matrix(ZZ,1,1,[1]), "r1_I"))
Gs.append((matrix(ZZ,1,1,[-1]), "r1_negI"))
Gs.append((identity_matrix(ZZ,2), "r2_I"))
Gs.append((matrix(ZZ,[[-1,0],[0,1]]), "r2_sig"))
Gs.append((matrix(ZZ,[[0,1],[1,0]]), "r2_hyp"))
Gs.append((matrix(ZZ,[[1,1],[1,2]]), "r2_fib"))
Gs.append((matrix(ZZ,[[1,2],[2,5]]), "r2_b"))
Gs.append((identity_matrix(ZZ,3), "r3_I"))
Gs.append((matrix(ZZ,[[0,0,1],[0,1,0],[1,0,0]]), "r3_anti"))
Gs.append((matrix(ZZ,[[1,2,3],[2,5,7],[3,7,11]]), "r3_b"))
Gs.append((matrix(ZZ,[[0,1,0],[1,0,1],[0,1,0]]), "SKIP"))  # det 0, replaced below
Gs.append((matrix(ZZ,[[2,1,0,0],[1,1,0,0],[0,0,1,2],[0,0,2,5]]), "r4_a"))
Gs.append((matrix(ZZ,[[0,1,0,0],[1,0,0,0],[0,0,0,1],[0,0,1,0]]), "r4_hyp"))
Gs.append((identity_matrix(ZZ,5), "r5_I"))
Gs.append((matrix(ZZ,[[0,0,0,0,1],[0,0,0,1,0],[0,0,1,0,0],[0,1,0,0,0],[1,0,0,0,0]]), "r5_anti"))
Gs.append((matrix(ZZ,[[1,1,0,0,0],[1,2,1,0,0],[0,1,2,1,0],[0,0,1,2,1],[0,0,0,1,2]]), "r5_tri"))
Gs.append((matrix(ZZ,[[1,1,0,0,1],[1,2,1,0,0],[0,1,3,1,0],[0,0,1,2,1],[1,0,0,1,3]]), "r5_rand"))
Gs.append((identity_matrix(ZZ,6), "r6_I"))
Gs.append((matrix(ZZ,[[0,1,0,0,0,0],[1,0,0,0,0,0],[0,0,0,0,0,1],[0,0,0,0,1,0],[0,0,0,1,0,0],[0,0,1,0,0,0]]), "r6_hyp"))
Gs.append((identity_matrix(ZZ,7), "r7_I"))

out = [check_G(G,lab) for G,lab in Gs if lab != "SKIP"]
print("RESULT: " + json.dumps({"cases": out, "ncases": len(out)}))
