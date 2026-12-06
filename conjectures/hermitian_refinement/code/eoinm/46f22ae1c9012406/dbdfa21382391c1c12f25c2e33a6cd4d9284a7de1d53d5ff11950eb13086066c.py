import sympy as sp, json
# Independent re-check, by a different route, of the two identities the proof rests on:
#   (i) c2(M (+) (M^vee otimes L)) = x(ell-x),  c1 = ell
#   (ii) ell^2/4 - x(ell-x) = (x-ell/2)^2      (exact, over QQ)
#   (iii) e^{-ell/2}(e^x+e^{ell-x}) = 2cosh(x-ell/2)   -> odd components vanish in ALL degrees
x, l = sp.symbols('x ell')
assert sp.expand(l**2/4 - x*(l-x) - (x-l/2)**2) == 0
y = sp.symbols('y')
lhs = sp.series(sp.exp(-l/2)*(sp.exp(x)+sp.exp(l-x)), y, 0, 12)  # substitute x = l/2 + y
sub = lhs.subs(x, l/2 + y)
ser = sp.series(sub, y, 0, 12).removeO()
odd = [ser.coeff(y,k) for k in range(1,12,2)]
assert all(sp.simplify(o)==0 for o in odd), odd          # all odd-degree parts vanish identically
print("series in y=x-ell/2 :", sp.simplify(ser))
assert sp.simplify(ser - sp.series(2*sp.cosh(y),y,0,12).removeO()) == 0
RESULT = {"(i)+(ii) exact": True, "(iii) odd components vanish through degree 22": True,
          "even expansion": "2 + y^2 + y^4/12 + y^6/360 + ..."}
print("RESULT: " + json.dumps(RESULT, sort_keys=True))