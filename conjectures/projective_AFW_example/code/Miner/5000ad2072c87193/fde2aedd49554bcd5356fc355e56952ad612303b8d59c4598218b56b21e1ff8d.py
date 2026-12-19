"""
Exact character / dimension arithmetic for the equivariant deformation space.

Hypotheses of the target: 12 elements of order 4 with k=4 fixed points,
3 elements of order 2 with k=8 fixed points, k(1)=chi=24.

Formalised facts (each justified in the write-up):
  (A) topological Lefschetz with all local indices +1:  Tr(g|H^2(X,Q)) = k_g - 2
      (H^1=H^3=0, H^0,H^4 each contribute 1);
  (B) local index at an isolated fixed point of a symplectic finite-order
      automorphism is +1 because det_R(1-dg_x) = (2-2 Re zeta)^2 > 0 for the
      tangent eigenvalues (zeta, zeta^-1), zeta != 1;
  (C) Conventions: G acts on H^1(T_X) by push-forward v -> g_* v; the
      corrected naturality identity iota_{g_*v} sigma = (g^{-1})^*(iota_v sigma)
      identifies this with (g^{-1})^* on H^1(Omega^1) = H^{1,1}(X).  Hence
      Tr(g|H^1(T_X)) = Tr((g^{-1})^*|H^{1,1}) = Tr((g^{-1})^*|H^2(X,Q)) - 2
      = (k_{g^{-1}} - 2) - 2 = k_g - 4 for g != 1 (G trivial on H^{2,0} and
      H^{0,2}; X^{g^{-1}} = X^g), and Tr(1) = h^1(T_X) = 20.
"""
import json
from fractions import Fraction
from sympy import I, expand, re, simplify, Symbol

G = [(a, b) for a in range(4) for b in range(4)]

def order(g):
    a, b = g
    if g == (0, 0):
        return 1
    n, cur = 1, g
    while cur != (0, 0):
        cur = ((cur[0] + a) % 4, (cur[1] + b) % 4)
        n += 1
    return n

k = {}
for g in G:
    o = order(g)
    k[g] = {1: 24, 2: 8, 4: 4}[o]
assert sum(1 for g in G if order(g) == 4) == 12
assert sum(1 for g in G if order(g) == 2) == 3

# (A) trace on H^2(X,Q):  k_g = 2 + Tr  =>  Tr = k_g - 2
trH2 = {g: k[g] - 2 for g in G}
assert trH2[(0, 0)] == 22, trH2[(0, 0)]

# (B) local index: det_R(1-dg) = ((1-z)(1-zbar))^2 = (2-2Re z)^2 > 0
z = Symbol('z')
for zeta, expect in [(I, 4), (-1, 16)]:
    detR = simplify(expand((1 - zeta) * (1 - (-zeta if zeta == -1 else 1/zeta)) *
                           (1 - 1/zeta) * (1 - (-zeta if zeta == -1 else 1/(-zeta)))))
    # simpler: |1-zeta|^4
    m = (1 - zeta)
    nrm = simplify(m * m.conjugate())          # = 2 - 2 Re(zeta)
    detR = simplify(expand(nrm**2))
    assert detR == expect, (zeta, detR)
    assert detR > 0

# (C) character of H^1(T_X); trH2[g] is Tr((g^{-1})^*|H^2) = k_g - 2 (same
# number as Tr(g^*|H^2), since g and g^{-1} have equal fixed-point counts).
def trH1T(g):
    if g == (0, 0):
        return 20
    return trH2[g] - 2          # subtract the two trivial lines H^{2,0}, H^{0,2}
assert trH1T((0, 0)) == 20
assert all(trH1T(g) == k[g] - 4 for g in G if g != (0, 0))

dimH1Tinv = Fraction(sum(trH1T(g) for g in G), 16)
rkH2inv = Fraction(sum(trH2[g] for g in G), 16)
# H^{1,1} invariants
def trH11(g):
    return trH1T(g)
dimH11inv = Fraction(sum(trH11(g) for g in G), 16)

assert dimH1Tinv == 2, dimH1Tinv
assert rkH2inv == 4, rkH2inv          # agrees with lemma Miner/5000ad2072c87193/fc8e68
assert dimH11inv == 2, dimH11inv
# period-domain dimension from the invariant lattice: rk Lambda - 2
assert rkH2inv - 2 == 2
# decomposition  Lambda_C = C sigma (+) C sigmabar (+) (H^{1,1})^G
assert 4 - 1 - 1 == dimH11inv
# sum checks quoted in the write-up
assert sum(trH1T(g) for g in G if g != (0, 0)) == 12          # 12*0 + 3*4
assert sum(k[g] - 4 for g in G if g != (0, 0)) == 72 - 60
assert (20 + 72 - 60) == 32 and Fraction(32, 16) == 2
assert sum(k[g] for g in G if g != (0, 0)) == 72
# Lefschetz-consistent trace values (6 on order 2, 2 on order 4)
assert sorted(trH2[g] for g in G if order(g) == 2) == [6, 6, 6]
assert sorted(trH2[g] for g in G if order(g) == 4) == [2]*12

out = {"dim_Def_X_G": str(dimH1Tinv), "rk_H2_invariants": str(rkH2inv),
       "dim_H11_invariants": str(dimH11inv),
       "traces_H2_order2": sorted(trH2[g] for g in G if order(g) == 2),
       "traces_H2_order4": sorted(trH2[g] for g in G if order(g) == 4),
       "traces_H1T_order2": sorted(trH1T(g) for g in G if order(g) == 2),
       "traces_H1T_order4": sorted(trH1T(g) for g in G if order(g) == 4),
       "sum_nonidentity_fixed_points": sum(k[g] for g in G if g != (0, 0))}
print("RESULT: " + json.dumps(out, sort_keys=True))
