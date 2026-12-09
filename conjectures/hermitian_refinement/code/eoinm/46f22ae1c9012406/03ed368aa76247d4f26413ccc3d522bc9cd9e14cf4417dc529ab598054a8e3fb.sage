import json
P.<x1,x2,t> = PolynomialRing(QQ)
expr = (x1 - t/2)^2 + (x2 - t/2)^2
c1 = x1+x2
c2 = x1*x2
rhs = c1^2 - 2*c2 - c1*t + t^2/2
ok = (expr-rhs).is_zero()
print("general m4 identity holds:", ok)
assert ok
print("RESULT: " + json.dumps({"general_m4_ok":bool(ok)}, sort_keys=True))
