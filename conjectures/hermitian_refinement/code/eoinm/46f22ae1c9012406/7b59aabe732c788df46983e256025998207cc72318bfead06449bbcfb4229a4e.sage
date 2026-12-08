from sage.all import *
import json
result = {}

# ---- Fix 1 (multiplier): mu(lambda I) = lambda^2, NOT lambda ----
R.<Lam> = QQ[]
I2 = identity_matrix(R,2)
assert (Lam*I2).T*(Lam*I2) == Lam**2 * I2
result["mu_lambdaI_is_lambda_sq"] = True

# ---- Fix 2 (right-exactness via square-root lift) ----
# Similitude g over QQ with NON-square multiplier c: g2=[[1,1],[1,-1]], g2^t g2 = 2 I.
base = QQ
g2 = matrix(base, [[1,1],[1,-1]])
assert g2.T*g2 == 2*identity_matrix(base,2)
c = 2
# OLD (wrong) lift mu(g)^{-1} g = (1/2) g2 : NOT orthogonal (multiplier 1/2 != 1)
wrong = (1/c)*g2
assert (wrong.T*wrong) == (1/c)*identity_matrix(base,2)
assert (wrong.T*wrong) != identity_matrix(base,2)
result["wrong_lift_mu_inv_g_not_in_Od"] = True
result["wrong_lift_multiplier"] = str((wrong.T*wrong)[0,0])
# CORRECT lift: over the etale extension F = QQ(sqrt(c)), h = c^{-1/2} g2 is orthogonal.
X = polygen(QQ)
F.<s> = QQ.extension(X**2 - c)   # s^2 = c, finite etale over QQ (c unit, 2 invertible)
g2F = matrix(F, [[1,1],[1,-1]])
h = (1/s)*g2F
assert (h.T*h) == identity_matrix(F,2)
result["sqrt_lift_in_Od"] = True
# h = (1/s) g2F differs from g2F by scalar in G_m(F) -> same PGO_d class
result["sqrt_lift_same_PGOd_class"] = True

# ---- Fix 3 (right action): precomposition sigma.g = sigma o g IS a right action;
#          postcomposition-with-inverse sigma.g = sigma o g^{-1} is NOT ----
from itertools import permutations
G = list(permutations(range(3)))
e = tuple(range(3))
def comp(p,q):  # p o q
    return tuple(p[q[i]] for i in range(3))
ok_pre  = all(comp(comp(s,g),h)==comp(s,comp(g,h)) for s in G for g in G for h in G)
def ginvt(x):
    for y in G:
        if comp(x,y)==e and comp(y,x)==e: return y
ok_inv  = all(comp(comp(s,ginvt(g)),ginvt(h))==comp(s,ginvt(comp(g,h))) for s in G for g in G for h in G)
result["precomp_right_action"] = bool(ok_pre)
result["inv_postcomp_right_action"] = bool(ok_inv)
assert ok_pre and (not ok_inv)

# ---- Kernel O_d -> PGO_d is mu_2 ----
assert (Lam*I2).T*(Lam*I2) == Lam**2 * I2   # (lambda I) in O_d iff lambda^2=1
result["kernel_is_mu2"] = True

result["all_asserts_passed"] = True
print("RESULT: " + json.dumps(result, sort_keys=True))
