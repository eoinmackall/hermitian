from fractions import Fraction
from itertools import product

# Encode elements of F_2^3 by integer bitmasks; coordinate i is its bit.
def coords(x):
    return tuple((x >> i) & 1 for i in range(3))

def weight(x):
    return sum(coords(x))

def dot(a, x):
    return sum(ai * xi for ai, xi in zip(coords(a), coords(x))) % 2

def q_mod_2(x):
    # Representative in [0,2) of -(weight)/2 modulo 2Z.
    r = -Fraction(weight(x), 2) % 2
    return r

expected_q = {
    (1, 1, 2): [Fraction(-1, 2), Fraction(-1, 2), Fraction(1)],
    (1, 2, 3): [Fraction(-1, 2), Fraction(1, 2), Fraction(1)],
    (2, 2, 2): [Fraction(1), Fraction(1), Fraction(1)],
}
# q_mod_2 returns [0,2), so compare after reducing expected values modulo 2.
def mod2(x):
    return x % 2

rows = []
seen_weight_patterns = set()
for a in range(1, 8):
    W = [x for x in range(8) if dot(a, x) == 0]
    assert len(W) == 4 and 0 in W
    nonzero = [x for x in W if x != 0]
    weights = tuple(sorted(weight(x) for x in nonzero))
    qs = sorted(q_mod_2(x) for x in nonzero)
    expected = sorted(mod2(q) for q in expected_q[weights])
    assert qs == expected, (a, weights, qs, expected)
    seen_weight_patterns.add(weights)
    rows.append({"a": coords(a), "nonzero": [coords(x) for x in nonzero],
                 "weights": list(weights), "q_representatives": [str(v) for v in qs]})
assert seen_weight_patterns == {(1, 1, 2), (1, 2, 3), (2, 2, 2)}
print("checked all 7 two-dimensional subspaces as kernels of nonzero F_2-linear functionals")
print("RESULT: " + __import__('json').dumps({"rows": rows, "all_checks_passed": True}, sort_keys=True))