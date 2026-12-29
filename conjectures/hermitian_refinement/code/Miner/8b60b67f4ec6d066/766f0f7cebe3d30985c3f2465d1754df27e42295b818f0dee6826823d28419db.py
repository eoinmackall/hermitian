import itertools
import json

B = list(itertools.product(range(8), repeat=2))
signs = list(itertools.product((1, -1), repeat=2))
matrices = []
for typ in ("D", "X", "U", "V"):
    for eps, delta in signs:
        if typ == "D":
            M = ((eps, 0), (0, delta))
        elif typ == "X":
            M = ((0, eps), (delta, 0))
        elif typ == "U":
            M = ((eps, 4), (4, delta))
        else:
            M = ((4, eps), (delta, 4))
        matrices.append((typ, eps, delta, M))
assert len(matrices) == 16 and len(B) == 64

def addmod8(x, y):
    return ((x[0] + y[0]) % 8, (x[1] + y[1]) % 8)

def submod8(x, y):
    return ((x[0] - y[0]) % 8, (x[1] - y[1]) % 8)

def apply(M, b):
    return ((M[0][0]*b[0] + M[0][1]*b[1]) % 8,
            (M[1][0]*b[0] + M[1][1]*b[1]) % 8)

def q_numerator_mod16(b):
    # q(b) = -numerator/8 modulo 2Z; numerator modulo 16 determines q.
    return (-(b[0]*b[0] + b[1]*b[1])) % 16

def q_is_zero(b):
    # q(b)=0 iff b[0]^2+b[1]^2 is divisible by 16.
    return (b[0]*b[0] + b[1]*b[1]) % 16 == 0

def exactly_one_odd_coordinate(b):
    return (b[0] % 2 + b[1] % 2) == 1

# Check the hypothesis on every listed matrix directly: it induces a bijection
# of B and preserves q (equality of q values, not merely their vanishing).
for typ, eps, delta, M in matrices:
    images = [apply(M, b) for b in B]
    assert len(set(images)) == len(B), (typ, eps, delta, "not an automorphism")
    assert all(q_numerator_mod16(apply(M, b)) == q_numerator_mod16(b) for b in B), (typ, eps, delta, "does not preserve q")

P = []
for typ, eps, delta, M in matrices:
    P.append({b for b in B if q_is_zero(submod8(apply(M, b), b))})

def expected(R, S):
    typR, epsR, deltaR, _ = R
    typS, epsS, deltaS, _ = S
    return (typR in ("D", "U") and typS in ("D", "U")
            and ((epsR == 1 and epsS == 1) or (deltaR == 1 and deltaS == 1)))

true_pairs = 0
pairs_checked = 0
for i, R in enumerate(matrices):
    for j, S in enumerate(matrices):
        actual = any(b in P[i] and b in P[j] and exactly_one_odd_coordinate(b) for b in B)
        assert actual == expected(R, S), (R[:3], S[:3], actual, expected(R, S))
        true_pairs += int(actual)
        pairs_checked += 1
assert pairs_checked == 256
assert true_pairs == 28
print("RESULT: " + json.dumps({"matrices_checked": 16, "pairs_checked": pairs_checked, "true_pairs": true_pairs}, sort_keys=True))