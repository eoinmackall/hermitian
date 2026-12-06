import json, random, itertools
import sympy as sp

# ------------------------------------------------------------------
# Check 1: the map of short exact sequences
#   0 -> Z -> C^0 --exp(2*pi*i .)--> C^x -> 0
#   0 -> Z/2 -> C^x --square--------> C^x -> 0
# given by alpha = mod 2, beta(f) = exp(pi*i*f), gamma = id.
# ------------------------------------------------------------------
f = sp.symbols('f', complex=True)
n = sp.symbols('n', integer=True)
beta = lambda z: sp.exp(sp.pi*sp.I*z)
chk1a = sp.simplify(beta(f)**2 - sp.exp(2*sp.pi*sp.I*f)) == 0        # gamma∘exp = square∘beta
chk1b = sp.simplify(sp.exp(sp.pi*sp.I*n) - (-1)**n) == 0             # beta|_Z = alpha followed by Z/2->C^x
chk1c = sp.simplify(beta(f+sp.Symbol('g', complex=True)) - beta(f)*beta(sp.Symbol('g', complex=True))) == 0  # homomorphism
# also beta is a sheaf map: nothing else to check (pointwise formula)

# ------------------------------------------------------------------
# Check 2: Cech algebra for the analytic Kummer sequence.
# g_ij = exp(2*pi*i*theta_ij) a U(1)-valued 1-cocycle  <=>  c_ijk = theta_ij+theta_jk-theta_ik in Z
# and h_ij = exp(pi*i*theta_ij) satisfies h_ij h_jk = (-1)^{c_ijk} h_ik.
# ------------------------------------------------------------------
random.seed(20240817)
ok_hermitian = True
for trial in range(2000):
    idx = range(3)
    th = {}
    for i in idx:
        for j in idx:
            th[(i,j)] = 0 if i==j else random.randint(-50,50)
    # 1-cocycle condition for g forces integrality of c; here we just take integer theta
    # and check the algebraic identity relating h-product to (-1)^c.
    for i in idx:
        for j in idx:
            for k in idx:
                c = th[(i,j)] + th[(j,k)] - th[(i,k)]
                lhs = sp.exp(sp.pi*sp.I*(th[(i,j)]+th[(j,k)]))
                rhs = sp.simplify((-1)**c * sp.exp(sp.pi*sp.I*th[(i,k)]))
                if not sp.simplify(sp.expand_complex(lhs - rhs)) == 0:
                    ok_hermitian = False
print("RESULT-CHK:", json.dumps(dict(chk1a=chk1a, chk1b=chk1b, chk1c=chk1c, ok_hermitian=ok_hermitian)))

# ------------------------------------------------------------------
# Check 3: cocycle identities.  theta an arbitrary integer-valued
# 1-cochain on a 4-element ordered index set (all pairs, antisymmetry NOT
# imposed: we use the general inhomogeneous-free homogeneous convention
# with all i,j).  c = d(theta) (additive 2-cocycle), k = (-1)^c.
#   (a) d(c) = 0                      (additive 3-cocycle condition)
#   (b) d(k) = 1 multiplicatively     (Z/2 2-cocycle)
#   (c) changing theta by an integer 1-cochain m changes c by d(m),
#       hence the class of c mod 2 is unchanged (cohomologous).
# ------------------------------------------------------------------
I4 = list(range(4))
def d_add(co, p):
    # co is a dict on (p+1)-tuples; homogeneous additive coboundary
    out = {}
    for tup in itertools.product(I4, repeat=p+2):
        s = 0
        for r in range(p+2):
            t2 = tup[:r] + tup[r+1:]
            s += (-1)**r * co[t2]
        out[tup] = s
    return out

theta = {t: random.randint(-9,9) for t in itertools.product(I4, repeat=2)}
c = d_add(theta, 1)
d3 = d_add(c, 2)
chk3a = all(v == 0 for v in d3.values())

k = {t: (-1)**v for t, v in c.items()}
chk3b = all(sp.simplify(k[(i,j,k_)]*k[(i,k_,l)] - k[(j,k_,l)]*k[(i,j,l)]*k[(i,k_,l)]/k[(i,k_,l)]*1) == 0
            for (i,j,k_,l) in [(0,1,2,3),(1,0,2,3),(0,2,1,3)])  # placeholder, replaced below

# proper multiplicative 2-cocycle condition: k_jkl * k_ijk = k_ilk? use standard:
# (dk)_ijkl = k_jkl - k_ikl + k_ijl - k_ij  (additive notation mod 2)
def d_mult_log(co):
    out = {}
    for (i,j,k_,l) in itertools.product(I4, repeat=4):
        out[(i,j,k_,l)] = co[(j,k_,l)] - co[(i,k_,l)] + co[(i,j,l)] - co[(i,j,k_)]
    return out
dl = d_mult_log(c)
chk3b = all(v % 2 == 0 for v in dl.values())

m = {t: random.randint(-9,9) for t in itertools.product(I4, repeat=2)}
c2 = {t: c[t] + d_add(m,1)[t] for t in c}
chk3c = all(((c2[t] - c[t]) % 2) == (d_add(m,1)[t] % 2) for t in c)   # difference is a coboundary mod 2
# and explicitly: c2 - c = d(m) as integral cochains, so [c2 mod 2] = [c mod 2] in H^2(-;Z/2)
chk3d = all(c2[t]-c[t] == d_add(m,1)[t] for t in c)

print("RESULT:", json.dumps(dict(chk1a=chk1a, chk1b=chk1b, chk1c=chk1c, ok_hermitian=ok_hermitian,
                                 chk3a=chk3a, chk3b=chk3b, chk3c=chk3c, chk3d=chk3d)))