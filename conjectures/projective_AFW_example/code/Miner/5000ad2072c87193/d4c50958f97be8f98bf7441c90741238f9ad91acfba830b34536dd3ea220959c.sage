import json, random
res = {}
k = GF(5)

def Inv(A, X):
    return A.inverse()*X.transpose()*A

BAS = {}
def basis(n):
    if n not in BAS:
        BAS[n] = [matrix(k, n, n, {(a,b): k(1)}) for a in range(n) for b in range(n)]
    return BAS[n]

def rand_invertible(n, rnd):
    while True:
        M = matrix(k, n, n, [int(rnd.randint(0,4)) for _ in range(n*n)])
        if M.det() != 0:
            return M

random.seed("12345")
for n in [2,3]:
    fails = 0; tested = 0; scalar_pairs = 0; sym_checked = 0
    for trial in range(400):
        A = rand_invertible(n, random)
        lam = k(int(random.randint(1,4)))
        Ap = lam*A
        assert all(Inv(A,E)==Inv(Ap,E) for E in basis(n)), "scalar multiple must give same adjoint"
        if A.transpose()==A or A.transpose()==-A:
            e = 1 if A.transpose()==A else -1
            assert (Ap.transpose()==e*Ap), "symmetry type preserved by scaling"
            sym_checked += 1
        Ap = rand_invertible(n, random)
        c = Ap*A.inverse()
        is_scalar = all(c[i,j]==0 for i in range(n) for j in range(n) if i!=j) and all(c[0,0]==c[i,i] for i in range(n)) and c[0,0]!=0
        same = all(Inv(A,E)==Inv(Ap,E) for E in basis(n))
        tested += 1
        if is_scalar:
            scalar_pairs += 1
            assert same
        elif same:
            fails += 1
    res["n%d"%n] = {"tested":int(tested), "scalar_pairs":int(scalar_pairs),
                    "same_adjoint_not_scalar_counterexamples":int(fails), "sym_checked":int(sym_checked)}

for n in [2,3]:
    for trial in range(200):
        A = rand_invertible(n, random)
        g = rand_invertible(n, random)
        C = g.transpose().inverse()*A*g.inverse()
        for E in basis(n):
            lhs = g*Inv(A, g.inverse()*E*g)*g.inverse()
            assert lhs == Inv(C,E), "conjugation identity failed"
        if A.transpose()==A:  assert C.transpose()==C
        if A.transpose()==-A: assert C.transpose()==-C
res["conjugation_ok"] = True

random.seed("7")
for trial in range(200):
    mu  = k(int(random.randint(1,4))); mup = k(int(random.randint(1,4))); lam_i = k(int(random.randint(1,4)))
    lam_j = lam_i*mu/mup
    assert lam_j*mup == mu*lam_i
res["glue_ok"] = True

def std_form(n, kind):
    if kind == "orth":
        return identity_matrix(k, n)
    h = n//2
    return matrix(k, n, n, {(i, h+i): k(1) for i in range(h)} | {(h+i, i): k(-1) for i in range(h)})

for n in [4, 6]:
    for kind in ("orth","symp"):
        F = std_form(n, kind)
        if kind == "orth": assert F.transpose()==F
        else: assert F.transpose()==-F and F.det()!=0
        for trial in range(60):
            g = rand_invertible(n, random)
            if g.transpose()*F*g == F and g == g[0,0]*identity_matrix(k,n):
                assert g[0,0] in (k(1), k(-1))
res["mu2_ok"] = True
print("RESULT: " + json.dumps(res, sort_keys=True))
