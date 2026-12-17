import json
from fractions import Fraction as F

# ---------- exact helpers ----------
def zero_m(n): return [[0]*n for _ in range(n)]
def eye(n):
    A = zero_m(n)
    for i in range(n): A[i][i] = 1
    return A
def E(k,l,n):
    A = zero_m(n); A[k][l] = 1; return A
def matmul(A,B,n): return [[sum(A[i][k]*B[k][j] for k in range(n)) for j in range(n)] for i in range(n)]
def transpose(A,n): return [[A[j][i] for j in range(n)] for i in range(n)]
def matvec(A,v,n): return [sum(A[i][j]*v[j] for j in range(n)) for i in range(n)]
def addm(A,B,n): return [[A[i][j]+B[i][j] for j in range(n)] for i in range(n)]
def add_v(u,v,n): return [a+b for a,b in zip(u,v)]
def smat(A,c,n): return [[c*A[i][j] for j in range(n)] for i in range(n)]

def det_exact(M):
    """Exact determinant over Q by Gaussian elimination with Fractions."""
    n = len(M)
    M = [[F(x) for x in row] for row in M]
    d = F(1)
    for c in range(n):
        p = None
        for i in range(c, n):
            if M[i][c] != 0:
                p = i; break
        if p is None:
            return F(0)
        if p != c:
            M[c], M[p] = M[p], M[c]
            d = -d
        pv = M[c][c]
        d = d*pv
        M[c] = [x/pv for x in M[c]]
        for i in range(n):
            if i != c and M[i][c] != 0:
                f = M[i][c]
                M[i] = [a - f*b for a,b in zip(M[i], M[c])]
    return d

results = []

for n in [1,2,3,4]:
    for eps in [1,-1]:
        if eps == -1 and n % 2 == 1:
            continue
        h = n//2
        if eps == 1:
            S = eye(n); Sinv = eye(n)
        else:
            S = zero_m(n)
            for i in range(h):
                S[i][i+h] = 1; S[i+h][i] = -1
            Sinv = smat(S,-1,n)
        assert matmul(Sinv,S,n) == eye(n) and matmul(S,Sinv,n) == eye(n)
        def tau(a): return matmul(matmul(Sinv, transpose(a,n), n), S, n)
        def q(u,v): return sum(u[i]*S[i][j]*v[j] for i in range(n) for j in range(n))
        bm = [E(k,l,n) for k in range(n) for l in range(n)]
        vv = [[1 if j==i else 0 for j in range(n)] for i in range(n)]

        # ---- hypotheses on (q, tau) ----
        # (i) defining property q(a x,y)=q(x,tau(a)y)
        for a in bm:
            for x in vv:
                for y in vv:
                    assert q(matvec(a,x,n),y) == q(x, matvec(tau(a),y,n))
        # eps-symmetry
        for x in vv:
            for y in vv:
                assert q(x,y) == eps*q(y,x)
        # involution properties (hypothesised in the target statement)
        for a in bm:
            assert tau(tau(a)) == a
        for a in bm:
            for b in bm:
                assert tau(matmul(a,b,n)) == matmul(tau(b),tau(a),n)
                assert tau(addm(a,b,n)) == addm(tau(a),tau(b),n)
        assert tau(eye(n)) == eye(n)
        # (iii) q(tau(a)x,y)=q(x,ay)  -- the only identity used in the proof
        for a in bm:
            for x in vv:
                for y in vv:
                    assert q(matvec(tau(a),x,n),y) == q(x, matvec(a,y,n))
        # corrected anti-multiplicativity chain, each step an instance of (iii)/(i)
        for a in bm:
            for b in bm:
                for x in vv:
                    for y in vv:
                        lhs = q(matvec(matmul(tau(b),tau(a),n),x,n), y)
                        mid1 = q(matvec(tau(a),x,n), matvec(b,y,n))
                        mid2 = q(x, matvec(matmul(a,b,n),y,n))
                        rhs = q(matvec(tau(matmul(a,b,n)),x,n), y)
                        assert lhs == mid1 == mid2 == rhs
        # the WRONG chain the verifier refuted: must indeed fail somewhere (sanity)
        if n >= 2:
            a, b, x, y = E(0,0,n), E(0,1,n), vv[0], vv[1]
            lhs = q(matvec(matmul(tau(b),tau(a),n),x,n), y)
            mid = q(matvec(tau(a),x,n), matvec(tau(b),y,n))
            wrong_chain_values = (lhs, mid)
        else:
            wrong_chain_values = None
        # ---- the two adjoints ----
        Mhat = [[q(vv[i], vv[j]) for j in range(n)] for i in range(n)]
        assert Mhat == S
        Mad = [[q(vv[j], vv[i]) for j in range(n)] for i in range(n)]   # ad_q: y |-> q(y,-)
        for i in range(n):
            for j in range(n):
                assert Mhat[i][j] == eps*Mad[i][j]
        assert det_exact(Mhat) != 0 and det_exact(Mad) != 0

        for m in [1,2]:
            def apply_f(x,p):
                R = zero_m(n)
                for j in range(m):
                    R = addm(R, matmul(x[j], p[j], n), n)
                return R
            def act_P(p,a):     return [matmul(pj,a,n) for pj in p]
            def act_Ptau(x,a):  return [matmul(tau(a),xj,n) for xj in x]
            def act_V(a,v):     return matvec(a,v,n)
            def Phi(x,v,p,w):   return q(matvec(apply_f(x,p),w,n), v)          # target formula
            def Phi_lem(x,v,p,w): return q(v, matvec(apply_f(x,p),w,n))        # lemma a70392 formula

            pbs = [[E(k,l,n) if jj==j else zero_m(n) for jj in range(m)]
                   for j in range(m) for k in range(n) for l in range(n)]
            xb  = [[E(k,l,n) if jj==j else zero_m(n) for jj in range(m)]
                   for j in range(m) for k in range(n) for l in range(n)]
            def one_tuple(j):   return [eye(n) if jj==j else zero_m(n) for jj in range(m)]

            # (A) balancing in the P-slot
            for x in xb:
                for v in vv:
                    for a in bm:
                        for p in pbs:
                            for w in vv:
                                assert Phi(x,v,act_P(p,a),w) == Phi(x,v,p,act_V(a,w))
            # (B) balancing in the V-slot (uses (iii))
            for x in xb:
                for v in vv:
                    for a in bm:
                        for p in pbs:
                            for w in vv:
                                assert Phi(act_Ptau(x,a),v,p,w) == Phi(x,act_V(a,v),p,w)
            # (C) additivity in each slot
            for x1 in xb[:3]:
                for x2 in xb[:3]:
                    for v in vv:
                        for p in pbs[:2]:
                            for w in vv:
                                assert Phi([addm(a,b,n) for a,b in zip(x1,x2)],v,p,w) == \
                                       Phi(x1,v,p,w)+Phi(x2,v,p,w)
            for x in xb[:3]:
                for v1 in vv:
                    for v2 in vv:
                        for p in pbs[:2]:
                            for w in vv:
                                assert Phi(x,add_v(v1,v2,n),p,w) == Phi(x,v1,p,w)+Phi(x,v2,p,w)
            for x in xb[:3]:
                for v in vv:
                    for p1 in pbs[:2]:
                        for p2 in pbs[:2]:
                            for w in vv:
                                assert Phi(x,v,[addm(a,b,n) for a,b in zip(p1,p2)],w) == \
                                       Phi(x,v,p1,w)+Phi(x,v,p2,w)
                    for w1 in vv[:2]:
                        for w2 in vv[:2]:
                            for p in pbs[:2]:
                                assert Phi(x,v,p,add_v(w1,w2,n)) == Phi(x,v,p,w1)+Phi(x,v,p,w2)

            # (D) matrix of theta_P in the Psi-coordinates is EXACTLY block diag of m copies of S
            dom = [(j,i) for j in range(m) for i in range(n)]
            cod = [(jp,ip) for jp in range(m) for ip in range(n)]
            M = []
            for (jp,ip) in cod:
                row = []
                for (j,i) in dom:
                    p = one_tuple(jp); w = vv[ip]
                    row.append(Phi(one_tuple(j), vv[i], p, w))
                M.append(row)
            B = zero_m(m*n)
            for j in range(m):
                for ip in range(n):
                    for i in range(n):
                        B[j*n+ip][j*n+i] = S[ip][i]
            assert M == B, (n, eps, m)
            d = det_exact(M)
            assert d == 1, (n, eps, m, str(d))

            # (E) theta = eps * (lemma's theta')
            for x in xb[:6]:
                for v in vv:
                    for p in pbs[:6]:
                        for w in vv:
                            assert Phi(x,v,p,w) == eps*Phi_lem(x,v,p,w)

            # (F) Psi_1 and Phi_1 are two-sided inverses
            def Phi1(x, v):
                return [matvec(tau(x[j]),v,n) for j in range(m)]
            for x in xb:
                for v in vv:
                    y = Phi1(x,v)
                    for p in pbs:
                        for w in vv:
                            assert sum(Phi(one_tuple(j), y[j], p, w) for j in range(m)) == Phi(x,v,p,w)
            for j in range(m):
                for i in range(n):
                    got = Phi1(one_tuple(j), vv[i])
                    exp = [vv[i] if jj==j else [0]*n for jj in range(m)]
                    assert got == exp

            results.append(dict(n=n, eps=eps, m=m, det_theta=str(d),
                                theta_is_block_diag_S=True, theta_eq_eps_theta_prime=True,
                                balancing_ok=True, Psi1_inverse_ok=True,
                                wrong_chain_values=[str(v) for v in wrong_chain_values] if wrong_chain_values else None))

print("RESULT: " + json.dumps({"cases": results, "all_ok": True, "n_cases": len(results)}, sort_keys=True))
