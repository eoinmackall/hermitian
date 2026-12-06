import sympy as sp, json

# Verify the algebraic identities used in the proof, in a commutative ring
# (Chern classes are commuting cohomology classes).
r, h1, h2, ell = sp.symbols('r h1 h2 ell')          # r=rank, h1=ch_1, h2=ch_2

# --- Identity 1: components of C_ell(v)=exp(-ell/2) ch(v) up to degree 4.
ch = r + h1 + h2
ex = 1 - ell/2 + ell**2/8            # exp(-ell/2): degree 0,2,4 pieces
prod = sp.expand(ex*ch)
deg0 = prod.as_coefficients_dict()   # not used; extract by homogeneity instead
# homogeneous pieces with deg(r)=0, deg(h1)=deg(ell)=2 (weight 1), deg(h2)=deg(ell^2) (weight 2)
w = sp.Symbol('w')
prodw = sp.expand((1 - w*ell/2 + w**2*ell**2/8)*(r + w*h1 + w**2*h2))
coef = {j: sp.expand(sp.Diff(er := 0, 0) ) for j in []}
comp = {j: sp.expand(prodw.coeff(w, j)) for j in range(3)}
print("degree-0:", comp[0], " degree-2:", comp[1], " degree-4:", comp[2])
assert sp.simplify(comp[0]-r) == 0
assert sp.simplify(comp[1]-(h1 - r*ell/2)) == 0
assert sp.simplify(comp[2]-(h2 - ell*h1/2 + r*ell**2/8)) == 0
# rank 2, ch_1 = ell:
assert sp.simplify(comp[1].subs({r:2, h1:ell})) == 0
assert sp.simplify(comp[2].subs({r:2, h1:ell}) - (h2 - ell**2/4)) == 0

# --- Identity 2: for w=[E]-[F], a=c1(E), b=c2(E), c=c1(F), d=c2(F), lam=a-c:
a,b,c,d = sp.symbols('a b c d')
ch2w = sp.Rational(1,2)*a**2 - b - sp.Rational(1,2)*c**2 + d
lam = a - c
assert sp.simplify(sp.expand(ch2w + lam**2/2) - sp.expand(a*lam - (b-d))) == 0
assert sp.simplify(sp.expand(ch2w - lam**2/2) - sp.expand(c*lam - (b-d))) == 0

# --- Identity 3: Bezout step
assert sp.simplify(3*(sp.Rational(3,4)*ell**2) - 2*ell**2 - ell**2/4) == 0

print("RESULT: " + json.dumps({"identities_verified": True}))
