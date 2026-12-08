import json
import random as pyrandom
from sage.all import matrix, identity_matrix, GF

# ================= Pure-Python exact matrix helpers (list-of-lists) =========
def mmul(X, Y):
    return [[X[0][0]*Y[0][j] + X[0][1]*Y[1][j] for j in range(2)],
            [X[1][0]*Y[0][j] + X[1][1]*Y[1][j] for j in range(2)]]

def mT(X):   return [[X[0][0], X[1][0]], [X[0][1], X[1][1]]]
def madj(X): return [[X[1][1], -X[0][1]], [-X[1][0], X[0][0]]]   # [[a,b],[c,d]] -> [[d,-b],[-c,a]]
def mI(s):   return [[s, 0], [0, s]]
def det2(X): return X[0][0]*X[1][1] - X[0][1]*X[1][0]
def mneg(X): return [[-x for x in row] for row in X]

# psi_X = adj(X)^t is the polynomial part of (X^{-1})^t: (X^{-1})^t = adj(X)^t / det(X).
def psi(X):  return mT(madj(X))

def e_orth(X):
    # [X^t adj(X)^t - det(X) I,  adj(X) X - det(X) I] flattened (8 entries).
    # Both hold iff (X^{-1})^t X^t ... iff M_X = diag(X, (X^{-1})^t) satisfies M_X^t G M_X = G.
    dX = det2(X)
    P = mmul(mT(X), psi(X))      # X^t adj(X)^t
    Q = mmul(madj(X), X)         # adj(X) X
    return [P[0][0]-dX, P[0][1], P[1][0], P[1][1]-dX,
            Q[0][0]-dX, Q[0][1], Q[1][0], Q[1][1]-dX]

def e_defect(A, B, C, eps):
    # adj(A)^t adj(B)^t det(C) - eps det(A) det(B) adj(C)^t, flattened (4).
    # Holds iff psi_A psi_B = eps psi_C (i.e. the lower blocks of M_A M_B = eps M_C).
    L = mmul(psi(A), psi(B))
    dC = det2(C)
    P = [L[0][0]*dC, L[0][1]*dC, L[1][0]*dC, L[1][1]*dC]
    Q = mmul(mI(eps*det2(A)*det2(B)), psi(C))
    return [P[0]-Q[0][0], P[1]-Q[0][1], P[2]-Q[1][0], P[3]-Q[1][1]]

# ---------- spot checks against hand-computed literal values ----------
# X = [[1,2],[3,4]], det = -2, adj(X) = [[4,-2],[-3,1]]:
assert e_orth([[1, 2], [3, 4]]) == [0]*8
AA = [[1, 2], [3, 4]]
BB = [[5, 6], [7, 8]]
AB = mmul(AA, BB)
assert AB == [[19, 22], [43, 50]] and det2(AB) == 4
assert e_defect(AA, BB, AB, 1) == [0]*4
assert e_defect(AA, BB, mneg(AB), -1) == [0]*4
print("spot checks OK")

# ---------- grid verification of the polynomial identities ----------
# Every entry of every checked expression is a polynomial in the 8 variables
# (a,b,c,d) = A, (e,f,g,h) = B of degree <= 2 in EACH variable:
#   e_orth(X): X^t adj(X)^t and adj(X) X are degree <= 2 in each variable of X
#     (quadratic in the entries of X; for X = +/- A B each entry of X is
#     multilinear, so still degree <= 2 in each variable); det(X) degree <= 1.
#   e_defect: adj(A)^t, adj(B)^t, adj(C)^t, det(C) are each degree <= 1 in
#     every variable (adj(cX) = c adj(X) for 2x2), so the products have
#     degree <= 2 in each variable.
# A univariate polynomial over the domain ZZ of degree <= 2 with 4 distinct
# roots is zero. Inducting on the 8 coordinates (fix 7 grid values, the entry
# as a polynomial in the 8th vanishes at 4 points, hence its coefficients in
# powers of the 8th variable vanish on the 7-dim grid, and by induction they
# are the zero polynomial): vanishing on the product grid G^8,
# G = {-2,-1,0,1}, proves the identities as polynomial identities, i.e. for
# ALL A, B and eps = ±1.
G = [-2, -1, 0, 1]
cnt = 0
for a in G:
 for b in G:
  for c in G:
   for d in G:
    for e in G:
     for f in G:
      for g in G:
       for h in G:
        AA = [[a, b], [c, d]]
        BB = [[e, f], [g, h]]
        AB = mmul(AA, BB)
        assert e_orth(AA) == [0]*8, "orth X=A"
        assert e_orth(BB) == [0]*8, "orth X=B"
        assert e_orth(AB) == [0]*8, "orth X=AB"
        assert e_orth(mneg(AB)) == [0]*8, "orth X=-(AB)"
        assert e_defect(AA, BB, AB, 1) == [0]*4, "defect eps=+1, C=AB"
        assert e_defect(AA, BB, mneg(AB), -1) == [0]*4, "defect eps=-1, C=-(AB)"
        cnt += 1
print("grid points:", cnt)

# ---------- literal construction over ZZ/29 (Sage, exact) ----------
# C = e*A*B with e in {1, 28} (= +1, -1 in ZZ/29, e^2 = 1),
# M_X = diag(X, (X^{-1})^t) in GL_4; the hyperbolic form is
# G = [[0, I_2],[I_2, 0]] = [[0,0,1,0],[0,0,0,1],[1,0,0,0],[0,1,0,0]].
# Checks: Ar*Br == e*Cr,  M_X^t G M_X == G,  M_A M_B == e M_C,
#        M_A M_B M_C^{-1} == e I_4,  and the side fact det M_X == 1.
k = GF(29)
I4k = identity_matrix(k, 4)
G4k = matrix(k, 4, 4, [0, 0, 1, 0,
                       0, 0, 0, 1,
                       1, 0, 0, 0,
                       0, 1, 0, 0])
assert G4k[0,2] == 1 and G4k[1,3] == 1 and G4k[2,0] == 1 and G4k[3,1] == 1  # sanity on G
pyrandom.seed(int(20240517))

def randGL2():
    while True:
        M = matrix(k, 2, 2, [pyrandom.randint(0, 28) for _ in range(4)])
        if M.determinant() != 0:
            return M

def Mr(X):
    M = matrix(k, 4, 4, 0)
    detX = X.determinant()
    adjuT = X.adjugate().transpose()
    for i in range(2):
        for j in range(2):
            M[i, j] = X[i, j]
            M[i + 2, j + 2] = adjuT[i, j] / detX
    return M

n = 300
for _ in range(n):
    Ar, Br = randGL2(), randGL2()
    e = pyrandom.choice([1, 28])
    Cr = e * Ar * Br
    MAr, MBr, MCr = Mr(Ar), Mr(Br), Mr(Cr)
    assert Ar * Br == e * Cr
    for M in (MAr, MBr, MCr):
        assert M.transpose() * G4k * M == G4k
        assert M.determinant() == 1
    assert MAr * MBr == e * MCr
    MCr_inv = MCr.adjugate() / MCr.determinant()
    assert MCr_inv * MCr == I4k
    assert MAr * MBr * MCr_inv == e * I4k

print("RESULT: " + json.dumps({
    "spot_checks": "hand-computed literal values verified (X=[[1,2],[3,4]], A*B=[[19,22],[43,50]])",
    "polynomial_identities_on_grid": {
        "grid": "G^8, G = {-2,-1,0,1}; 4 > 2 >= degree in each variable; vanishing on grid => zero polynomial",
        "points_checked": int(cnt),
        "checked": ["X^t adj(X)^t == det(X) I and adj(X) X == det(X) I for X in {A, B, AB, -AB}",
                    "adj(A)^t adj(B)^t det(C) == eps det(A) det(B) adj(C)^t for (C,eps) in {(AB,1), (-AB,-1)}"],
    },
    "finite_field_ZZ29": {"trials": int(n), "seed": int(20240517),
                          "checked": ["Ar*Br == e*Cr", "M_X^t G M_X == G with G = [[0,I2],[I2,0]]",
                                      "det M_X == 1", "M_A M_B == e M_C", "M_A M_B M_C^{-1} == e I_4"]},
}, sort_keys=True))
