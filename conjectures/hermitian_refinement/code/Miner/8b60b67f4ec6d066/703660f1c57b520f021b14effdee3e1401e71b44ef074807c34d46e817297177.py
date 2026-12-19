import json
import sympy as sp

l, x, t = sp.symbols('ell x t')

def taylor_coeffs(expr, order):
    """coefficients of t^0..t^{order-1} of sp.series(expr, t, 0, order); each coeff is a
    polynomial in (ell, x) -- the homogeneous degree-n part of the formal Taylor series."""
    s = sp.series(expr, t, 0, order).removeO()
    s = sp.expand(s)
    return [sp.simplify(sp.expand(s.coeff(t, n))) for n in range(order)]

ORD = 6   # check all homogeneous pieces of total degree <= 5 in (ell, x)

# ---- A. the identity  e^{-ell/2} ( e^{x} + e^{ell - x} ) = 2 cosh(x - ell/2) := e^{u}+e^{-u},
#        u = x - ell/2, as formal power series in the two degree-2 variables ell, x:
#        the Taylor coefficients in the scaling parameter t agree in every degree < ORD.
lhs = sp.exp(-t*l/2)*(sp.exp(t*x) + sp.exp(t*l - t*x))
rhs = sp.exp(t*(x - l/2)) + sp.exp(t*(l/2 - x))
cl, cr = taylor_coeffs(lhs, ORD), taylor_coeffs(rhs, ORD)
for n in range(ORD):
    assert sp.simplify(cl[n] - cr[n]) == 0, ("identity fails in degree", n)

# ---- B. specialise to M trivial, x = c1(M) = 0 : e^{-ell/2}(1 + e^{ell}) = 2cosh(ell/2),
#        homogeneous degree-n pieces (n even: 2*(ell/2)^n/n!, n odd: 0)
lhs0 = sp.exp(-t*l/2)*(1 + sp.exp(t*l))
c0 = taylor_coeffs(lhs0, ORD)
for n in range(ORD):
    expect = 2*l**n/(sp.Integer(4)**(n//2)*sp.factorial(n)) if n % 2 == 0 else 0
    assert sp.simplify(c0[n] - expect) == 0, ("degree", n, str(c0[n]))
assert c0[0] == 2 and c0[1] == 0 and c0[2] == l**2/4 and c0[3] == 0
# c0[4] = ell^4/192 and c0[5]=0: these are the degree-8 and degree-10 components, which
# vanish in H^{*}(X^an) for a threefold, so e^{-ell/2}ch([1]+[L]) = 2 + ell^2/4 there.
assert c0[4] == l**4/192 and c0[5] == 0

# ---- C. degree-2 and degree-6 components (coefficients of odd powers of the degree-2 class)
#        vanish, as required for D_ell-self-duality via 6638e0 (component j -> (-1)^j component)
assert all(c0[n] == 0 for n in range(1, ORD, 2))

# ---- D. the same truncation statement in the ring Q[ell]/(ell^4):
R = sp.Poly(sp.expand(sum(c0[n] for n in range(4))), l, domain=sp.QQ)   # degrees 0..3
mod = sp.Poly(2 + l**2/4, l, domain=sp.QQ)
assert R.equals(mod) if hasattr(R, "equals") else (R - mod).is_zero
diffpoly = sp.Poly(sp.expand(c0[0]+c0[1]+c0[2]+c0[3]+c0[4] - (2 + l**2/4)), l, domain=sp.QQ)
q, r = sp.div(diffpoly, sp.Poly(l**4, l, domain=sp.QQ), domain=sp.QQ)
assert r.is_zero and q.as_expr() == sp.Rational(1,192)

out = {"A_identity_degrees_0_to_5": [str(c) for c in cr],
       "B_series_at_x=0": [str(c) for c in c0],
       "B_degree4_component": str(c0[2]),
       "C_odd_components_zero": True,
       "D_quotient_by_ell^4": str(q.as_expr()),
       "conclusion_e^{-ell/2}ch([1]+[L]) on a threefold": "2 + ell^2/4"}
print("RESULT: " + json.dumps(out, sort_keys=True))
