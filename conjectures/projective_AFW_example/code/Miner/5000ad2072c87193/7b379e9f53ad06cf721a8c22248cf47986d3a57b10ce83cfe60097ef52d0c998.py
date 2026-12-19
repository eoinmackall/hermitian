"""
Exact symbolic checks for the four repaired steps.

CHECK 1 (FIX 1a)  the definitional naturality of contraction,
        f^*( iota_{f_*W} eta ) = iota_W ( f^* eta ),
        for a GENERAL linear f on C^2 (generic 2x2 matrix A), a general affine
        vector field W and a general affine 2-form eta.  Both sides are computed
        from the definitions (f_*W)(y) = A W(A^{-1} y) and pullback of forms.

CHECK 2 (FIX 1b)  the WRONG base identity iota_{f_*W}(f^*eta) = f^*(iota_W eta)
        fails (M=C, f(z)=cz, W=d/dz, eta=dz : c^2 vs 1) -- so it must not be used.

CHECK 3 (FIX 1c)  the CORRECT equivariance (dagger_dagger)
        iota_{gamma_* v} sigma = (gamma^{-1})^* (iota_v sigma)
        holds identically for every gamma in SL_2 (symbolic SL_2 matrix), every
        constant v, sigma = dz1^dz2; and the WRONG variant
        iota_{(gamma^{-1})_* v} sigma = (gamma^{-1})^* (iota_v sigma)
        fails for gamma = diag(i,-i), v = d/dz1 (LHS -i dz2, RHS +i dz2).

CHECK 4 (FIX 2)   composition order: with psi = phi^{-1} o gamma one has
        phi o psi = gamma but psi o phi != gamma (non-commuting permutations).

CHECK 5 (FIX 3)   trace convention: for every matrix M of finite order with
        rational character, Tr(M^{-1}) = Tr(M); checked on all signed
        permutation matrices of size 4 (finite order, integer character).
"""
import json
from itertools import permutations, product
from sympy import symbols, Matrix, simplify, I, expand, det, Rational, conjugate

result = {}

# ---------------------------------------------------------------- CHECK 1
z1, z2, y1, y2 = symbols('z1 z2 y1 y2')
A = Matrix(2, 2, symbols('a00 a01 a02 a03'))
w = symbols('w11 w12 w10 w21 w22 w20')
W = [w[0]*z1 + w[1]*z2 + w[2], w[3]*z1 + w[4]*z2 + w[5]]          # affine field on source
cc = symbols('c0 c1 c2')
Cfun = cc[0] + cc[1]*y1 + cc[2]*y2                                  # eta = Cfun dy1^dy2

Y = Matrix([y1, y2])
Ainv = A.inv()
Win = [e.subs({z1: Ainv[0]*y1 + Ainv[1]*y2, z2: Ainv[2]*y1 + Ainv[3]*y2}) for e in W]
V = [simplify((A*Matrix(Win))[i]) for i in range(2)]                # V = f_*W on target

# iota_V eta  (eta = C dy1^dy2 ; iota_V(dy1^dy2) = V1 dy2 - V2 dy1)
alpha = [-simplify(V[1]*Cfun), simplify(V[0]*Cfun)]                 # coeffs of dy1, dy2
subs_f = {y1: A[0]*z1 + A[1]*z2, y2: A[2]*z1 + A[3]*z2}
g = [simplify(a.subs(subs_f)) for a in alpha]
# f^* dy_q = sum_j a_qj dz_j
LHS = [simplify(g[0]*A[0] + g[1]*A[2]), simplify(g[0]*A[1] + g[1]*A[3])]

# iota_W (f^* eta);  f^* eta = Cfun(Az) * det(A) dz1^dz2
Gfun = simplify(Cfun.subs(subs_f) * A.det())
RHS = [simplify(-Gfun*W[1]), simplify(Gfun*W[0])]
ok1 = (simplify(LHS[0]-RHS[0]) == 0) and (simplify(LHS[1]-RHS[1]) == 0)
assert ok1, (LHS, RHS)
# sanity: the two sides are genuinely non-trivial expressions, not both zero
assert not all(x == 0 for x in LHS) and not all(x == 0 for x in RHS)
assert len(LHS[0].args) > 1 or len(RHS[0].args) > 1
result["CHECK1_naturality_f^*(iota_{f_*W}eta)=iota_W(f^*eta)"] = bool(ok1)

# ---------------------------------------------------------------- CHECK 2
cz = symbols('c', nonzero=True)
zz = symbols('z')
# f(z)=c z, W=d/dz, eta=dz : LHS = (f^*eta)(f_*W) = c*dz -> as function c**2 ; RHS = f^*(1) = 1
fwd_W = cz                      # f_*W = c d/dz at f(z)
pullback_eta = cz               # f^*eta = c dz
LHS_false = simplify(pullback_eta * fwd_W)      # = c^2
RHS_false = 1
ok2 = (LHS_false != RHS_false)
assert ok2
result["CHECK2_wrong_identity_fails(c^2 vs 1)"] = (str(LHS_false), str(RHS_false), bool(ok2))

# ---------------------------------------------------------------- CHECK 3
a, b, cS, v1, v2 = symbols('a b c v1 v2')
d = (1 + b*cS)/a                                    # symbolic SL_2 matrix [[a,b],[c,d]]
Am = Matrix([[a, b], [cS, d]])
Ami = Am.inv()
def contract(u):
    # iota_u (dz1^dz2) = u1 dz2 - u2 dz1 ; return coeffs (dz1, dz2)
    return [-simplify(u[1]), simplify(u[0])]

def pullback(M, beta):
    # M linear, (Mz)_i = sum_j M[i,j] z_j ; (M)^* dz_j = sum_i M[i,j] dz_i
    # beta = b1 dz1 + b2 dz2 -> coeffs of (M)^* beta
    mm = [simplify(M[i]) for i in range(4)]
    return [simplify(beta[0]*mm[0] + beta[1]*mm[2]), simplify(beta[0]*mm[1] + beta[1]*mm[3])]

# LHS: iota_{A v} sigma
Av = [simplify((Am*Matrix([v1, v2]))[i]) for i in range(2)]
LHS_dd = contract(Av)                               # coeffs (dz1, dz2)
# RHS: (A^{-1})^*( iota_v sigma )
RHS_dd = pullback(Ami, contract([v1, v2]))
ok3a = (simplify(LHS_dd[0]-RHS_dd[0]) == 0) and (simplify(LHS_dd[1]-RHS_dd[1]) == 0)
assert ok3a, (LHS_dd, RHS_dd)
result["CHECK3a_dagger_dagger_holds_for_all_SL2"] = bool(ok3a)

# non-symplectic case must FAIL: same computation with det = k != 1
kk = symbols('k', nonzero=True)
Akm = Matrix([[a, b], [cS, d*kk]])
Akmi = Akm.inv()
Avk = [simplify((Akm*Matrix([v1, v2]))[i]) for i in range(2)]
LHSk = contract(Avk)
RHSk = pullback(Akmi, contract([v1, v2]))
ok3a_neg = not ((simplify(LHSk[0]-RHSk[0]) == 0) and (simplify(LHSk[1]-RHSk[1]) == 0))
assert ok3a_neg
result["CHECK3a_dagger_dagger_fails_when_det_ne_1"] = bool(ok3a_neg)

# the WRONG variant, concrete counterexample gamma = diag(i,-i), sigma=dz1^dz2, v=d/dz1
Gm = Matrix([[I, 0], [0, -I]])
Ginv = Gm.inv()
vv = Matrix([1, 0])
Gv = [simplify((Gm*vv)[i]) for i in range(2)]
wrong_LHS = [-Gv[1], Gv[0]]                                   # iota_{(gamma^{-1})_*v} sigma variant: use (gamma^{-1})_*v
Gi_v = [simplify((Ginv*vv)[i]) for i in range(2)]
wrong_LHS = contract(Gi_v)
wrong_RHS = pullback(Ginv, contract([1, 0]))
assert simplify(wrong_LHS[1] - wrong_RHS[1]) != 0
result["CHECK3b_wrong_variant_diag(i,-i)"] = {"LHS_dz2": str(wrong_LHS[1]),
                                              "RHS_dz2": str(wrong_RHS[1]),
                                              "differ": True}
correct_LHS = contract(Gv)
correct_RHS = pullback(Ginv, contract([1, 0]))
assert simplify(correct_LHS[0]-correct_RHS[0]) == 0 and simplify(correct_LHS[1]-correct_RHS[1]) == 0
result["CHECK3c_correct_variant_diag(i,-i)"] = {"LHS_dz2": str(correct_LHS[1]),
                                                "RHS_dz2": str(correct_RHS[1]), "equal": True}

# ---------------------------------------------------------------- CHECK 4
gamma = (1, 2, 3, 0)          # permutation of {0,1,2,3}
phi = (0, 2, 1, 3)
def comp(p, q):               # (p o q)(x) = p(q(x))
    return tuple(p[q[x]] for x in range(len(p)))
def inv(p):
    r = [0]*len(p)
    for x, y in enumerate(p):
        r[y] = x
    return tuple(r)
psi = comp(inv(phi), gamma)
assert comp(phi, psi) == gamma
assert comp(psi, phi) != gamma
result["CHECK4_composition_order"] = {"phi_o_psi_eq_gamma": True,
                                      "psi_o_phi_eq_gamma": False,
                                      "psi": list(psi), "phi_o_psi": list(comp(phi, psi)),
                                      "psi_o_phi": list(comp(psi, phi))}

# ---------------------------------------------------------------- CHECK 5
def signed_perm_mats(n=4):
    mats = []
    for p in permutations(range(n)):
        for s in product([1, -1], repeat=n):
            M = Matrix(n, n, lambda i, j: s[i] if p[j] == i else 0)
            mats.append(M)
    return mats
bad = []
for M in signed_perm_mats(4):
    o = 1
    P = M
    while P != Matrix.eye(4):
        P = P*M
        o += 1
        if o > 64:
            break
    assert o <= 64 and P == Matrix.eye(4)
    if simplify(M.trace() - conjugate(M.trace())) != 0:
        bad.append("non-real trace")
    if simplify(M.inv().trace() - M.trace()) != 0:
        bad.append((list(M), str(M.inv().trace()), str(M.trace())))
assert not bad, bad[:3]
result["CHECK5_Tr(M^-1)=Tr(M) for finite-order integer-char matrices"] = {
    "n_matrices_tested": len(signed_perm_mats(4)), "counterexamples": len(bad)}

print("RESULT: " + json.dumps(result, sort_keys=True))
