import json, sympy as sp

c1, c2, c3, ell, t = sp.symbols('c1 c2 c3 ell t')
x, y, alpha = sp.symbols('x y alpha')      # x = ch_1(v), y = ch_2(v), alpha = x - 2*ell

ch = sp.Integer(4) + c1 + (c1**2/sp.Integer(2) - c2) + (c1**3/sp.Integer(6) - c1*c2/sp.Integer(2) + c3/sp.Integer(3))
expf = 1 - ell/sp.Integer(2) + ell**2/sp.Integer(8) - ell**3/sp.Integer(48)
gr = sp.expand((ch*expf).subs({c1: t*c1, c2: t**2*c2, c3: t**3*c3, ell: t*ell}))
P = sp.Poly(gr, t)
coeffs = P.all_coeffs()
dmax = P.degree()
deg = {dmax - i: sp.expand(c) for i, c in enumerate(coeffs)}
assert sp.expand(sum(deg[k]*t**k for k in deg) - gr) == 0

# translate the graded pieces to the (x, y) notation:  x = c1, y = c1^2/2 - c2
def toxy(e):
    return sp.expand(e.subs({c1: x}).subs({c2: x**2/sp.Integer(2) - y}))

deg2 = toxy(deg[1])
deg4 = toxy(deg[2])
checks = {}
checks['rank']      = sp.expand(deg[0] - 4) == 0
checks['deg2']      = sp.expand(deg2 - (x - 2*ell)) == 0
checks['deg4']      = sp.expand(deg4 - (y - x*ell/sp.Integer(2) + ell**2/sp.Integer(2))) == 0
deg4_alpha = sp.expand(deg4.subs({x: alpha + 2*ell}))
checks['deg4_alpha']= sp.expand(deg4_alpha - (y - alpha*ell/sp.Integer(2) - ell**2/sp.Integer(2))) == 0
gamma = sp.expand(2*deg4_alpha)
checks['gamma']     = sp.expand(gamma - (2*y - alpha*ell - ell**2)) == 0
checks['gamma_alt'] = sp.expand(gamma - (2*y - x*ell + ell**2).subs({x: alpha + 2*ell})) == 0
checks['sq']        = sp.expand((x**2 - alpha**2).subs({x: alpha + 2*ell}) - (4*alpha*ell + 4*ell**2)) == 0
d_class = sp.expand(alpha**2 - gamma)
checks['final']     = sp.expand((ell**2 + ell*alpha - d_class) - (2*y - alpha**2)) == 0
checks['two']       = sp.expand((2*y - alpha**2) - ((2*y - x**2) + (x**2 - alpha**2)).subs({x: alpha + 2*ell})) == 0

res = dict(checks={k: bool(v) for k, v in checks.items()},
           deg2_expr=str(deg2), deg4_expr=str(deg4), deg4_alpha_expr=str(deg4_alpha),
           gamma_expr=str(gamma), d_expr=str(d_class))
assert all(checks.values()), res
print("RESULT: " + json.dumps(res, sort_keys=True))
