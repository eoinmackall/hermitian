import json
from fractions import Fraction

# 1) Cross-term identity, exact rational arithmetic over a grid:
ok1 = all(Fraction(2*e*(2*e-1),8) - Fraction(2*f*(2*f-1),8)
           == Fraction(2*s*(2*s-1),8) + s*f
           for e in range(-20,21) for f in range(-20,21) for s in [e-f])
# 2) deg-4 combination r(r-1)/8 * ell^2 with ell^2 = 2cA: equals s(2s-1)c/2 * A
ok2 = all(Fraction(2*s*(2*s-1),8)*2*c == Fraction(s*(2*s-1)*c,2)
           for s in range(-20,21) for c in range(-40,41,2))
# 3) parity: s(2s-1)c/2 integral <=> s even, c odd
ok3 = all((Fraction(s*(2*s-1)*c,2).denominator == 1) == (s % 2 == 0)
           for s in range(-20,21) for c in range(-41,42,2))
# 4) (a+h)^2 = a^2 + 2a.h + h^2 = 4 + 2 a.h + 2 = 6 + 2 a.h
assert (4 + 2*0 + 2) == 6
print("RESULT: " + json.dumps({"cross_term": ok1, "deg4_combo": ok2, "parity": ok3}, sort_keys=True))
