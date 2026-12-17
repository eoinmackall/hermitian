import json, random

# ---------- exact integer matrix helpers ----------
def zero_m(n): return tuple(tuple(0 for _ in range(n)) for _ in range(n))
def eye(n):
    M = [[0]*n for _ in range(n)]
    for i in range(n): M[i][i] = 1
    return tuple(tuple(r) for r in M)
def E(k,l,n):
    M = [[0]*n for _ in range(n)]
    M[k][l] = 1
    return tuple(tuple(r) for r in M)
def matmul(A,B,n):
    return tuple(tuple(sum(A[i][k]*B[k][j] for k in range(n)) for j in range(n)) for i in range(n))
def transpose(A,n): return tuple(tuple(A[j][i] for j in range(n)) for i in range(n))
def addm(A,B,n): return tuple(tuple(A[i][j]+B[i][j] for j in range(n)) for i in range(n))
def sum_ms(lst,n):
    Z = zero_m(n)
    for A in lst: Z = addm(Z,A,n)
    return Z
def matvec(A,v,n): return [sum(A[i][j]*v[j] for j in range(n)) for i in range(n)]
def add_v(u,v,n): return [a+b for a,b in zip(u,v)]

CONFIGS = [(1,1),(2,1),(2,-1),(3,1),(4,1),(4,-1)]
SEED = 20240518
results = []

for (n, eps) in CONFIGS:
    h = n//2
    if eps == 1:
        S = eye(n); Sinv = eye(n)
    else:
        rows = [[0]*n for _ in range(n)]
        for i in range(h):
            rows[i][i+h] = 1; rows[i+h][i] = -1
        S = tuple(tuple(r) for r in rows)
        Sinv = tuple(tuple(-S[i][j] for j in range(n)) for i in range(n))
    assert matmul(Sinv,S,n) == eye(n) and matmul(S,Sinv,n) == eye(n)
    def tau(a, Sinv=Sinv, S=S, n=n): return matmul(matmul(Sinv, transpose(a,n), n), S, n)
    def q(u,v, S=S, n=n): return sum(u[i]*S[i][j]*v[j] for i in range(n) for j in range(n))

    # sanity: tau is an involution, anti-multiplicative, and (iii) holds
    BM = [E(k,l,n) for k in range(n) for l in range(n)]
    VV = [[1 if j==i else 0 for j in range(n)] for i in range(n)]
    for a in BM:
        assert tau(tau(a)) == a
        for b in BM:
            assert tau(matmul(a,b,n)) == matmul(tau(b),tau(a),n)
    for a in BM:
        for x in VV:
            for y in VV:
                assert q(matvec(tau(a),x,n),y) == q(x,matvec(a,y,n))     # (iii)
                assert q(matvec(a,x,n),y) == q(x,matvec(tau(a),y,n))     # (i)

    mP, mPp, mPpp = 2, 3, 1

    def actP(p,a): return tuple(matmul(pj,a,n) for pj in p)
    def u_apply(Xu,p): return tuple(sum_ms([matmul(Xu[i][j],p[j],n) for j in range(mP)],n) for i in range(mPp))
    def f_apply(xf,qel): return sum_ms([matmul(xf[i],qel[i],n) for i in range(mPp)],n)
    def comp_gen(xf,Xu,m_out):
        return tuple(sum_ms([matmul(xf[i],Xu[i][j],n) for i in range(mPp)],n) for j in range(m_out))
    def comp_fu(xf,Xu):
        return comp_gen(xf,Xu,mP)
    def act_tau(x,b): return tuple(matmul(tau(b),xj,n) for xj in x)
    def theta(f_tuple,v,p,w): return q(matvec(sum_ms([matmul(f_tuple[j],p[j],n) for j in range(mP)],n),w,n),v)

    # generator sets: single matrix-unit tuples (incl. all-zero)
    def single_unit_tuples(k):
        out = [tuple(zero_m(n) for _ in range(k))]
        for j in range(k):
            for a in BM:
                out.append(tuple(a if jj==j else zero_m(n) for jj in range(k)))
        return out
    GU = single_unit_tuples(mPp*mP)      # flattened Xu (row-major)
    GF = single_unit_tuples(mPp)         # xf
    GP = single_unit_tuples(mP)          # p
    def unflatten_Xu(t): return tuple(tuple(t[i*mP+j] for j in range(mP)) for i in range(mPp))

    # triples (Xu, xf, p): exhaustive for n<=2, restricted+seeded-random sample for n>=3
    triples = []
    if n <= 2:
        for tu in GU:
            for tf in GF:
                for tp in GP:
                    triples.append((unflatten_Xu(tu), tf, tp))
    else:
        rng = random.Random(SEED)
        # all triples with at most one nonzero component
        for tu in GU: triples.append((unflatten_Xu(tu), tuple(zero_m(n) for _ in range(mPp)), tuple(zero_m(n) for _ in range(mP))))
        for tf in GF: triples.append((tuple(tuple(zero_m(n) for j in range(mP)) for i in range(mPp)), tf, tuple(zero_m(n) for _ in range(mP))))
        for tp in GP: triples.append((tuple(tuple(zero_m(n) for j in range(mP)) for i in range(mPp)), tuple(zero_m(n) for _ in range(mPp)), tp))
        while len(triples) < 240:
            tu = GU[rng.randrange(len(GU))]; tf = GF[rng.randrange(len(GF))]; tp = GP[rng.randrange(len(GP))]
            triples.append((unflatten_Xu(tu), tf, tp))
        triples = triples[:240]
    VVS = VV + [add_v(VV[i% n], VV[(i+1) % n], n) for i in range(n)]

    n_ok_b = 0; n_fail_false = 0; n_natur = 0; n_lin = 0; n_bal = 0; n_a = 0
    for (Xu, xf, p) in triples:
        # (5a) right A-linearity of u and of f' (on q = u(p)), and (a): (f'o u)(p.a) = (f'o u)(p).a
        for a in BM:
            up   = u_apply(Xu, p)
            upa  = u_apply(Xu, actP(p,a))
            assert upa == tuple(matmul(upi,a,n) for upi in up)          # u right A-linear
            assert f_apply(xf, actP(up,a)) == matmul(f_apply(xf,up),a,n) # f' right A-linear
            y = comp_fu(xf, Xu)
            lhs = sum_ms([matmul(y[j], actP(p,a)[j], n) for j in range(mP)], n)
            rhs = matmul(sum_ms([matmul(y[j], p[j], n) for j in range(mP)], n), a, n)
            assert lhs == rhs                                            # (a)
            n_lin += 1; n_a += 1
        # (5b) u^#(f'.b) = (u^# f').b   [tuple and pointwise] and the FALSE identity count
        for b in BM:
            xf_b = tuple(matmul(tau(b), xfi, n) for xfi in xf)          # (f'.b)(q) = tau(b) f'(q)
            y_b  = comp_fu(xf_b, Xu)                                     # components of u^#(f'.b)
            y    = comp_fu(xf, Xu)                                       # components of u^# f'
            assert y_b == act_tau(y, b)                                  # (b) as tuples
            up = u_apply(Xu, p)
            mid = matmul(tau(b), f_apply(xf, up), n)                     # tau(b) f'(u(p))
            lhs_pt = sum_ms([matmul(y_b[j], p[j], n) for j in range(mP)], n)
            rhs_pt = sum_ms([matmul(act_tau(y,b)[j], p[j], n) for j in range(mP)], n)
            assert lhs_pt == mid == rhs_pt                               # (b) pointwise
            n_ok_b += 1
            false_lhs = sum_ms([matmul(y[j], actP(p,b)[j], n) for j in range(mP)], n)  # (f'ou)(p.b) = f'(u(p)) b
            if false_lhs != mid:
                n_fail_false += 1
            # (d) A-balancedness of u^# (x) id, read in Phi_1 coordinates f (x) v -> (tau(f(e_j))v)_j
            for v in VVS[:min(3,len(VVS))]:
                left  = [matvec(tau(y_b[j]), v, n) for j in range(mP)]
                right = [matvec(tau(y[j]), matvec(b, v, n), n) for j in range(mP)]
                assert left == right
                n_bal += 1
        # (5e) naturality square on elementary tensors
        for w in VV:
            for v in VVS[:min(3,len(VVS))]:
                got  = theta(comp_fu(xf, Xu), v, p, w)
                want = q(matvec(f_apply(xf, u_apply(Xu,p)), w, n), v)
                assert got == want
                n_natur += 1
    # (5c) contravariance: (id)^# = id and (u' o u)^# = u^# o u'^#
    Xu_id = tuple(tuple(eye(n) if i==j else zero_m(n) for j in range(mPp)) for i in range(mPp))
    rng2 = random.Random(SEED+1)
    n_contr = 0
    # (id_{P'})^# = id  (u = id_{P'} acting on f' : P' -> A)
    assert comp_gen(xf, Xu_id, mPp) == tuple(xf)
    n_contr = 0
    for _ in range(60):
        # u' : P' -> P'' given by xp (mPpp x mPp); f'' : P'' -> A given by xpp
        xp = tuple(tuple(BM[rng2.randrange(len(BM))] if rng2.randrange(3) else zero_m(n)
                        for j in range(mPp)) for i in range(mPpp))
        xpp = tuple(BM[rng2.randrange(len(BM))] if rng2.randrange(3) else zero_m(n) for _ in range(mPpp))
        # u'^#(f'') is the P'-tuple with components_k = sum_i xpp[i]*xp[i][k]
        usharp_fpp = tuple(sum_ms([matmul(xpp[i], xp[i][k], n) for i in range(mPpp)], n)
                           for k in range(mPp))
        # u^#(u'^#(f'')) : components_j = sum_k usharp_fpp[k]*Xu[k][j]
        left = tuple(sum_ms([matmul(usharp_fpp[k], Xu[k][j], n) for k in range(mPp)], n)
                     for j in range(mP))
        # (u' o u)^#(f''): components_j = sum_i xpp[i]*(sum_k xp[i][k]*Xu[k][j])
        right = tuple(sum_ms([matmul(xpp[i], sum_ms([matmul(xp[i][k], Xu[k][j], n) for k in range(mPp)], n), n)
                              for i in range(mPpp)], n) for j in range(mP))
        assert left == right
        n_contr += 1

    results.append(dict(n=n, eps=eps, instances_b=n_ok_b, fails_false=n_fail_false,
                        natur_ok=True, lin_ok=True, bal_ok=True, contr_ok=True,
                        n_lin=n_lin, n_a=n_a, n_natur=n_natur, n_bal=n_bal, n_contr=n_contr,
                        n_triples=len(triples)))

print("RESULT: " + json.dumps({"cases": results, "all_ok": True, "seed": SEED,
                               "configs": [list(c) for c in CONFIGS]}, sort_keys=True))
