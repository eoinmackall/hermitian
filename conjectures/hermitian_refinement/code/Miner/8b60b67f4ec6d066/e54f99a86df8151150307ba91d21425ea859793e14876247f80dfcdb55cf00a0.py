from fractions import Fraction
import itertools
import json

mods = [4] * 14 + [8] * 2
zero = (0,) * 16
g = (2, 0, 1, 1, 1, 1, 0, 0, 0, 0, 0, 0, 2, 2, 0, 0)
v = tuple(2 if i in {0, 1, 8, 9} else 0 for i in range(14)) + (0, 0)

def add(a, b):
    return tuple((x + y) % m for x, y, m in zip(a, b, mods))

def smul(k, a):
    return tuple((k * x) % m for x, m in zip(a, mods))

def neg(a):
    return tuple((-x) % m for x, m in zip(a, mods))

def qval(a):
    return (-Fraction(sum(x * x for x in a[:14]), 4)
            - Fraction(sum(x * x for x in a[14:]), 8))

def beta(a, b):
    return (-Fraction(sum(x * y for x, y in zip(a[:14], b[:14])), 2)
            - Fraction(sum(x * y for x, y in zip(a[14:], b[14:])), 4))

def xact(a):
    b = list(a)
    for i in range(6):
        b[i] = (-b[i]) % 4
    for i in range(6, 14, 2):
        b[i] = (-a[i + 1]) % 4
        b[i + 1] = a[i] % 4
    return tuple(b)

def yact(a):
    b = list(a)
    for i in range(2):
        b[i] = (-b[i]) % 4
    for i in range(10, 14):
        b[i] = (-b[i]) % 4
    for i in range(14, 16):
        b[i] = (-b[i]) % 8
    return tuple(b)

S = [add(smul(k, g), smul(l, v)) for k in range(4) for l in range(2)]
Sset = set(S)
assert len(Sset) == 8
assert g in Sset and v in Sset
assert all(add(s, t) in Sset for s in S for t in S)
assert all(neg(s) in Sset for s in S)
assert smul(4, g) == zero and smul(2, v) == zero
assert all((qval(s) / 2).denominator == 1 for s in S)
assert {xact(s) for s in S} == Sset
assert {yact(s) for s in S} == Sset
assert all(xact(yact(s)) == yact(xact(s)) for s in S)

r = (0,) * 14 + (4, 4)
assert r not in Sset
z = (0,) * 14 + (1, 0)
assert smul(8, z) == zero
assert all(smul(k, z) != zero for k in range(1, 8))
assert all(beta(z, s) == 0 for s in S)

# If 2*sum(c_i^2)+sum(d_j^2)=16, then c_i^2<=8 and d_j^2<=16.
# Thus these are exhaustive lists of possible integer lifts of each residue.
def lifts(res, i):
    if i < 14:
        return [c for c in range(-2, 3) if c * c <= 8 and c % 4 == res]
    return [c for c in range(-4, 5) if c * c <= 16 and c % 8 == res]

norm16_solutions = []
checked_lifts = 0
for s in S:
    choices = [lifts(res, i) for i, res in enumerate(s)]
    assert all(choices)
    for cs in itertools.product(*choices):
        checked_lifts += 1
        N = 2 * sum(c * c for c in cs[:14]) + sum(c * c for c in cs[14:])
        if N == 16:
            norm16_solutions.append((s, cs))
assert norm16_solutions == []

result = {
    "S_order": len(Sset),
    "q_isotropic": True,
    "G_stable": True,
    "r_not_in_S": True,
    "z_order": 8,
    "z_in_S_perp": True,
    "integer_lifts_checked": checked_lifts,
    "norm_16_solutions": len(norm16_solutions),
}
print("RESULT: " + json.dumps(result, sort_keys=True))