import json
import sympy as sp

res = {}

# ---------------------------------------------------------------------------
# (1) Adjoint involution is unchanged when the (line-bundle-valued) form is
#     replaced by q' = q tensor id_{N^{otimes 2}} : in a local frame of N the
#     matrix of q' equals the matrix of q, and more generally scaling the form
#     by an invertible scalar does not change the adjoint involution.
#     tau_Q(A) := Q^{-1} A^T Q  is characterised by  q(Av,w) = q(v, tau_Q(A) w).
# ---------------------------------------------------------------------------
def adjoint_check(n, Q_entries, name):
    Q = sp.Matrix(n, n, Q_entries)
    assert Q.det() != 0, name + ": form degenerate"
    A = sp.Matrix(n, n, list(sp.symbols("a0:%d" % (n*n))))
    lam = sp.symbols("lambda", nonzero=True)
    # adjoint w.r.t. lam*Q must equal adjoint w.r.t. Q
    tau_Q = sp.simplify((Q**-1) * A.T * Q)
    tau_lQ = sp.simplify(((lam*Q)**-1) * A.T * (lam*Q))
    zero = sp.simplify(tau_lQ - tau_Q) == sp.zeros(n, n)
    assert zero, "scaling changed the adjoint"
    # the defining identity  (A v)^T Q w = v^T Q tau_Q(A) w  for all v,w
    v = sp.Matrix(n, 1, list(sp.symbols("v0:%d" % n)))
    wv = sp.Matrix(n, 1, list(sp.symbols("w0:%d" % n)))
    gap = sp.simplify(((A*v).T*Q*wv - v.T*Q*(tau_Q*wv))[0, 0])
    assert gap == 0, "adjoint does not satisfy its defining identity"
    # epsilon-symmetry of the form, and tau o tau = id
    eps = None
    Qt = sp.simplify(Q.T)
    for e in (1, -1):
        if sp.simplify(Qt - e*Q) == sp.zeros(n, n):
            eps = e
    assert eps is not None, "form is not eps-symmetric"
    tt = sp.simplify((Q**-1) * tau_Q.T * Q)
    ident = sp.simplify(tt - A) == sp.zeros(n, n)
    assert ident, "adjoint is not an involution"
    return {"n": n, "eps": eps, "detQ": str(Q.det()),
            "scaling_leaves_adjoint_fixed": bool(zero), "adjoint_is_involution": bool(ident),
            "adjoint_defining_identity": bool(gap == 0)}

res["adjoint_symmetric_n3"] = adjoint_check(
    3, lambda i, j: sp.Symbol("q%d%d" % (min(i, j), max(i, j))), "sym")
J = sp.Matrix(4, 4, lambda i, j: (1 if (i == 0 and j == 1) or (i == 2 and j == 3) else
                                 (-1 if (i == 1 and j == 0) or (i == 3 and j == 2) else 0)))
res["adjoint_skew_n4"] = adjoint_check(4, lambda i, j: J[i, j], "skew")

# ---------------------------------------------------------------------------
# (2) Twisting data:  E' = E (x) N , M' = M (x) N^{(x)2}, q' = (x) id .
#     With c1(E') = c1(E) + n*g , c1(M') = c1(M) + 2*g  and the form identity
#     2c1(E) = n c1(M), check 2c1(E') = n c1(M')  (needed for consistency of
#     the normalisation c1(E')/n = c1(M')/2 = ell/2 used by aea13e).
# ---------------------------------------------------------------------------
cE, cM, g, n = sp.symbols("c_E c_M g n")
lhs = sp.expand(2*(cE + n*g))
rhs = sp.expand(n*(cM + 2*g))
res["c1_identity_preserved"] = bool(sp.simplify(lhs - rhs.subs({cM: sp.solve(sp.Eq(2*cE - n*cM, 0), cM)[0]})) == 0)
assert res["c1_identity_preserved"]

# ---------------------------------------------------------------------------
# (3) Morita/twist relation  Theta_{E'} = mu_{[N]} o Theta_E  and the two
#     consequences used in the proof (exact cancellation of exponentials):
#     (a) Hodge:  e^{-ell/2} ch([N] w) = e^{-ell_0/2} ch(w)   when ell = ell_0 + 2c
#     (b) duality: [N][M] = [L][N]^{-1}  when [L] = [N]^2 [M]
# ---------------------------------------------------------------------------
c, c0, w = sp.symbols("c c_0 w", real=True)   # c = c1(N), c0 = c1(M)/... (formal chars)
ell0 = sp.Symbol("ell0")
ell = ell0 + 2*c
a = sp.simplify(sp.exp(-ell/2) * sp.exp(c) * w - sp.exp(-ell0/2) * w)
res["hodge_cancellation"] = bool(a == 0)
assert res["hodge_cancellation"]
NL, NM, NN = sp.symbols("[L] [M] [N]")
res["duality_consistency"] = bool(sp.simplify(NN*NM - NL*NN**(-1)).factor() == 0 or
                                  sp.simplify((NN*NM - NL/NN).factor() == 0)) or \
    bool(sp.factor((NN*NM - NL/NN).subs({NL: NN**2*NM})) == 0)

# ---------------------------------------------------------------------------
# (4) Sanity check of the whole theorem in the simplest case X = elliptic
#     curve, B = O_X, tau = id:  KU^0 = Z (+) Z*lam, lam^2 = 0, dual of 1+m*lam
#     is 1-m*lam, tensoring by [N]=1+k*lam.  Theta = mult. by [N].
#     Check rk(Theta v)=rk(v), Theta(v^vee)=[L]Theta(v)^vee with [L]=[N]^2,
#     and Theta(H_0) = H_ell formally (rank-1 part untouched).
# ---------------------------------------------------------------------------
r, k, m = sp.symbols("r k m", integer=True)   # v = r + m*lam (lam^2=0), N = 1 + k lam
def mul(x, y):   # multiply (a,b) ~ a + b*lam
    (a1, b1), (a2, b2) = x, y
    return (a1*a2, a1*b2 + a2*b1)
def dual(x):
    a, b = x          # (1+ b/a ... ) dual of a bundle class r+m lam : r=1 -> 1-m lam
    return (a, -b)
v = (r, m)
N = (1, k)
L = mul(N, N)                       # [L] = [N]^2
lhs = mul(N, dual(v))               # Theta(v^vee) = [N] v^vee
rhs = mul(L, dual(mul(N, v)))       # [L] Theta(v)^vee
res["elliptic_duality_identity"] = bool(lhs[0]-rhs[0] == 0 and sp.simplify(lhs[1]-rhs[1]) == 0)
res["elliptic_rank_preserved"] = bool(sp.simplify(mul(N, v)[0] - v[0]) == 0)
res["L_class_even"] = str(2*k)        # c1(L) = 2 c1(N) is divisible by 2, as required
res["L_check"] = bool(sp.simplify(L[0] - 1) == 0 and L[1] == 2*k)
assert res["elliptic_rank_preserved"] and res["elliptic_duality_identity"] and res["L_check"]
print("RESULT: " + json.dumps(res, sort_keys=True))
