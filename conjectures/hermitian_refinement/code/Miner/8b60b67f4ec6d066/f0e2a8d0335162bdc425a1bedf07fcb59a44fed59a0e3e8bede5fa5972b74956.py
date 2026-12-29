import itertools
import json

# Bitmask representation of F_2^6: bits 0,1,2 are v_1,v_2,v_3 and
# bits 3,4,5 are w_1,w_2,w_3. Addition is bitwise XOR.
def span(basis):
    S = {0}
    for b in basis:
        S = S | {x ^ b for x in tuple(S)}
    return frozenset(S)

def cycle_block(x, shift):
    y = 0
    for j in range(3):
        if x & (1 << (shift+j)):
            y |= 1 << (shift + (j+1) % 3)
    return y

def g(x):
    return cycle_block(x, 0) | cycle_block(x, 3)

def image(P):
    return frozenset(g(x) for x in P)

X = range(64)
R = frozenset(range(1, 8)) | frozenset({8, 16, 32})
assert g(0) == 0
assert all(g(x ^ y) == (g(x) ^ g(y)) for x in X for y in X)
assert all(g(g(g(x))) == x for x in X)
assert image(R) == R

# Every subspace of dimension at most 3 is the span of one of these bases.
subspaces = set()
for k in range(4):
    for basis in itertools.combinations(range(1, 64), k):
        subspaces.add(span(basis))
assert {k: sum(len(P) == 2**k for P in subspaces) for k in range(4)} == {
    0: 1, 1: 63, 2: 651, 3: 1395
}

valid = {P for P in subspaces if P.isdisjoint(R)}
assert {k: sum(len(P) == 2**k for P in valid) for k in range(4)} == {
    0: 1, 1: 53, 2: 379, 3: 343
}
assert all(image(P) in valid for P in valid)

# Compute the <g>-orbits on the valid subspaces.
unseen = set(valid)
orbits = []
while unseen:
    P = next(iter(unseen))
    orbit = {P}
    Q = image(P)
    while Q != P:
        orbit.add(Q)
        Q = image(Q)
    assert orbit <= valid and len(orbit) in (1, 3)
    unseen -= orbit
    orbits.append(orbit)

orbits_by_dimension = {k: [] for k in range(4)}
for orbit in orbits:
    P = next(iter(orbit))
    k = len(P).bit_length() - 1
    assert len(P) == 2**k
    orbits_by_dimension[k].append(orbit)

orbit_counts = {k: len(orbits_by_dimension[k]) for k in range(4)}
assert orbit_counts == {0: 1, 1: 19, 2: 129, 3: 119}
assert sum(orbit_counts.values()) == 268

# Additional exact check of orbit sizes and subspace counts.
orbit_size_frequencies = {
    k: {s: sum(len(O) == s for O in orbits_by_dimension[k]) for s in (1, 3)}
    for k in range(4)
}
assert orbit_size_frequencies == {
    0: {1: 1, 3: 0},
    1: {1: 2, 3: 17},
    2: {1: 4, 3: 125},
    3: {1: 7, 3: 112},
}

result = {
    "valid_subspace_counts": {k: sum(len(P) == 2**k for P in valid) for k in range(4)},
    "orbit_counts": orbit_counts,
    "total_orbits": sum(orbit_counts.values()),
    "orbit_size_frequencies": orbit_size_frequencies,
}
print("RESULT: " + json.dumps(result, sort_keys=True))