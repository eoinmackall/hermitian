import json

# Coordinates 1,...,6 are the row sums; coordinates 7 and 8 are the
# even-row-sum coordinates for rows 2 and 6, respectively.
def phi_term(term):
    j, k = term
    v = [0] * 8
    v[j - 1] ^= 1
    if k % 2 == 0 and j == 2:
        v[6] ^= 1
    if k % 2 == 0 and j == 6:
        v[7] ^= 1
    return tuple(v)

def add(*vectors):
    return tuple(__import__('functools').reduce(int.__xor__, bits, 0) for bits in zip(*vectors))

def phi(terms):
    return add(*(phi_term(t) for t in terms))

def s(j):
    return [(j, k) for k in range(4)]

C = [(1,1),(3,1),(4,1),(5,1),(6,1),(6,3)]
E = s(1) + [(3,1),(4,1),(4,2),(5,0),(6,1),(6,2)]
G = [(2,1),(2,2),(3,1),(3,2),(5,2),(5,3),(6,1),(6,2)]
J = [(3,1),(3,2),(5,1),(5,2),(6,1),(6,3)]

zero = (0,) * 8
PhiC = phi(C)
PhiE = phi(E)
PhiG = phi(G)
PhiJ = phi(J)
PhiCE = phi(C + E)
PhiJG = phi(J + G)
pairs = [(PhiC, PhiJ), (PhiE, PhiG), (PhiCE, PhiJG)]

# The map kills each relation s_j-s_1, so it descends to R/2R.
for j in range(2, 7):
    assert phi(s(j) + s(1)) == zero  # minus and plus coincide mod 2

assert PhiC == add(*[(tuple(1 if i == r else 0 for i in range(8))) for r in [0,2,3,4]])
assert PhiE == add(*[(tuple(1 if i == r else 0 for i in range(8))) for r in [2,4,7]])
assert PhiG == add(*[(tuple(1 if i == r else 0 for i in range(8))) for r in [6,7]])
assert PhiJ == zero
assert PhiCE == add(PhiC, PhiE)
assert PhiJG == add(PhiJ, PhiG)
assert all(pair != (zero, zero) for pair in pairs)
assert len(set(pairs)) == 3

result = {
    'Phi(C)': PhiC,
    'Phi(J)': PhiJ,
    'Phi(E)': PhiE,
    'Phi(G)': PhiG,
    'Phi(C+E)': PhiCE,
    'Phi(J+G)': PhiJG,
    'pairs': pairs,
}
print('RESULT: ' + json.dumps(result, sort_keys=True))