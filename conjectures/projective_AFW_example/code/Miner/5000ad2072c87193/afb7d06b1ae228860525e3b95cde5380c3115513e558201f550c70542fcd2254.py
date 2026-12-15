import json
from collections import defaultdict

# Universal (free) unital associative ring with involution on generators.
# Monomial = tuple of atoms (gen, e), e=0 -> gen, e=1 -> tau(gen).  Every (B,tau) is a quotient,
# so a Z-linear identity valid here is valid for every ring with involution, of every degree.
UNIT = ()
def mul(u, v): return u + v
def tauw(u): return tuple((g, 1 - e) for (g, e) in reversed(u))
def add(x, y):
    d = defaultdict(int)
    for m, c in list(x.items()) + list(y.items()):
        d[m] += c
    return {m: c for m, c in d.items() if c}
def neg(x): return {m: -c for m, c in x.items()}
def smul(k, x): return {m: k * c for m, c in x.items() if k * c}
def mulE(x, y):
    d = {}
    for m, c in x.items():
        for n, e in y.items():
            if e: d = add(d, smul(c * e, {mul(m, n): 1}))
    return d
def tauE(x): return {tauw(m): c for m, c in x.items()}
ONE = {UNIT: 1}
var = lambda g, e=0: {((g, e),): 1}

P, Q, X, Y, A, C, F, M = [var(g) for g in ["p","q","x","y","a","c","f","m"]]
A1 = var("aa"); X1, X2, Y1, Y2 = var("x1"), var("x2"), var("y1"), var("y2")
h  = lambda u, v: mulE(tauE(u), v)          # regular +1-Hermitian form h(u,v)=tau(u)v
tw = lambda f, a: mulE(tauE(a), f)          # tau-twisted right action on Hom_B(P,B): (f.a)(x)=tau(a)f(x)
ev = lambda p, m: tauE(mulE(m, p))          # biduality evaluation
ha = lambda u, v: add(h(u[0], v[1]), neg(h(u[1], v[0])))   # standard hyperbolic (-1)-form

ck = {}
ck["tau_antimult"]     = tauE(mulE(A, C)) == mulE(tauE(C), tauE(A))
ck["tau_involutive"]   = tauE(tauE(X)) == X
ck["tau_unital"]       = tauE(ONE) == ONE
ck["tau_additive"]     = tauE(add(smul(3, X), smul(-2, Y))) == add(smul(3, tauE(X)), smul(-2, tauE(Y)))
ck["reg_sesqui"]       = h(mulE(P, A), mulE(Q, C)) == mulE(tauE(A), mulE(h(P, Q), C))
ck["reg_herm_plus"]    = h(X, Y) == tauE(h(Y, X))                      # +1-Hermitian
ck["adj_2nd_linear"]   = h(X, mulE(Y, C)) == mulE(h(X, Y), C)          # adjoint is right B-linear
ck["adj_right_linear"] = tauE(mulE(X, A)) == tw(tauE(X), A)            # p -> h(p,-) is right B-linear
ck["twist_action"]     = mulE(tauE(C), tw(F, A)) == tw(F, mulE(A, C))  # (f.a).c = f.(ac)
ck["twist_unit"]       = tw(F, ONE) == F
ck["ev_right_linear"]  = ev(mulE(P, A), M) == mulE(tauE(A), ev(P, M))  # ev is right B-linear
ck["ev_hom_twist"]     = ev(P, tw(M, A)) == mulE(ev(P, M), A)
ck["bidual_recover"]   = tauE(tauE(M)) == M                            # double dual = identity
ck["hyp_sesqui"]       = ha((mulE(X1, A1), mulE(X2, A1)), (mulE(Y1, C), mulE(Y2, C))) == \
                         mulE(tauE(A1), mulE(ha((X1, X2), (Y1, Y2)), C))
ck["hyp_herm_minus"]   = ha((Y1, Y2), (X1, X2)) == neg(tauE(ha((X1, X2), (Y1, Y2))))
# a nondegenerate +1-Hermitian form makes the adjoint an isomorphism: check it is a
# right-B-linear map into (Hom, ._tau) and that the fixed-point symmetry is exactly hermiticity
# the adjoint of an s-Hermitian form lands in the tau-fixed points of Hom, i.e. phi = phi^dag o c:
# expressed as: h(x,y) = tau(h(y,x))  <=>  the adjoint equals its own tau-transpose
ck["adjoint_symmetry"] = (h(X, Y) == tauE(h(Y, X))) and (tauE(h(Y, X)) == tauE(tauE(h(X, Y))))
# nondegeneracy of the regular form: adjoint x -> tau(x) is bijective (tau involutive)
ck["reg_adj_bij"]      = tauE(tauE(X)) == X

assert all(ck.values()), {k: v for k, v in ck.items() if not v}
print("RESULT: " + json.dumps({"universal_ok": True, "checks": ck}, sort_keys=True))
