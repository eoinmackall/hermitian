import sympy as sp, json, random
random.seed(20240617)

def check(n):
    r = {}
    ok = True
    for trial in range(40):
        def rnd():
            while True:
                M = sp.Matrix(n, n, lambda i,j: sp.Rational(random.randint(-4,4), 1))
                if M.det() != 0:
                    return M
        Ta, Tb, Tc, A = rnd(), rnd(), rnd(), sp.Matrix(n,n, lambda i,j: sp.Rational(random.randint(-5,5)))
        g, h = rnd(), rnd()
        hab, hbc, hac = Ta.inv()*Tb, Tb.inv()*Tc, Ta.inv()*Tc
        if hab*hbc != hac: ok = False
        if hab*hbc*hac.inv() != sp.eye(n): ok = False
        if Tc.inv()*Ta != hac.inv(): ok = False
        pa = lambda M: Ta*M*Ta.inv()
        pb = lambda M: Tb*M*Tb.inv()
        if sp.simplify(pb(A) - pa(hab*A*hab.inv())) != sp.zeros(n,n): ok = False
        Ad = lambda G,M: G*M*G.inv()
        if sp.simplify(Ad(g,Ad(h,A)) - Ad(g*h,A)) != sp.zeros(n,n): ok = False
        if sp.simplify(pa(Ad(g,Ad(h,A))) - pa(Ad(g*h,A))) != sp.zeros(n,n): ok = False
    r["identities_40_random_exact_trials"] = ok

    # kernel of Ad = scalar matrices via linear algebra:  g commutes with all E_ij  <=>  g = lam I
    sy = sp.symbols(f"g00:{n*n}")          # row-major:  g_ij = sy[n*i+j]
    G = sp.Matrix(n, n, list(sy))
    polys = []
    for i in range(n):
        for j in range(n):
            E = sp.zeros(n, n); E[i, j] = 1
            C = G*E - E*G
            polys += [sp.expand(C[a,b]) for a in range(n) for b in range(n)]
    offdiag = [sy[n*i + j] for i in range(n) for j in range(n) if i != j]
    diag     = [sy[n*i + i] - sy[0] for i in range(1, n)]
    targets = offdiag + diag
    H = sp.groebner(targets, *sy, order='lex')
    Gb = sp.groebner(polys, *sy, order='lex')
    r["commutant_is_scalars"] = bool(all(H.reduce(p)[1] == 0 for p in polys)
                                     and all(Gb.reduce(t)[1] == 0 for t in targets))
    lam = sp.Symbol('lam')
    r["det_scalar"] = ((lam*sp.eye(n)).det() == lam**n)
    return r

out = {str(n): check(n) for n in (1, 2, 3, 5, 7)}
assert all(all(v.values()) for v in out.values()), out
print("RESULT: " + json.dumps(out, sort_keys=True))
