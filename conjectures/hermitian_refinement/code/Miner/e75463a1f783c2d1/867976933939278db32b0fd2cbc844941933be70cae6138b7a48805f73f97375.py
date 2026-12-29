from fractions import Fraction
import json

def evaluate(u, c):
    assert 1 <= u <= 5 and 1 <= c <= 5 and u != c
    a = {j: (0 if j == u else (1 if j == c else 2)) for j in range(1, 6)}
    b = {k: (0 if k == u else 2) for k in range(1, 6)}
    epsilon, e, f = 1, 2, 4
    q = (-Fraction(1, 2) * sum(x*x for x in a.values())
         - Fraction(e*e, 8)
         - Fraction(5, 4) * (b[1]**2 + b[2]**2)
         - Fraction(3, 2) * b[3]**2
         - Fraction(1, 4) * (b[4]**2 + b[5]**2)
         - Fraction(1, 2) * sum(a[j]*b[j] for j in range(1, 6))
         - Fraction(1, 2) * b[3] * (b[1] + b[2])
         - epsilon - Fraction(7, 8) * f*f + epsilon*b[1]
         + Fraction(f, 2) * (b[1] + b[2] + b[3]))
    return q, tuple(b[k] for k in range(1, 6))

expected_q = {1: -36, 2: -34, 3: -31, 4: -36, 5: -36}
seen = []
for u in range(1, 6):
    for c in range(1, 6):
        if c == u:
            continue
        q, btuple = evaluate(u, c)
        assert q == expected_q[u], (u, c, q)
        # For an integer representative q, q+2Z is zero iff q is even.
        assert q.denominator == 1
        is_zero_mod_2Z = (q.numerator % 2 == 0)
        assert is_zero_mod_2Z == (u != 3), (u, c, q)
        seen.append((u, c, str(q), btuple))
assert len(seen) == 20
print(json.dumps({"checked_pairs": len(seen), "expected_q": expected_q, "all_assertions_passed": True}, sort_keys=True))
print("RESULT: " + json.dumps({"status": "ok", "pairs_checked": 20}, sort_keys=True))