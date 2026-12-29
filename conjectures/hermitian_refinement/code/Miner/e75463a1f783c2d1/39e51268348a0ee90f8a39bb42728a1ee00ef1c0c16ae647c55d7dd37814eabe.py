import json
from collections import Counter

# Exact exhaustive computation in F_2^6. Bit i of an integer is coordinate i+1,
# with coordinates ordered (v1,v2,v3,w1,w2,w3).
def span(generators):
    result = {0}
    for g in generators:
        result |= {x ^ g for x in list(result)}
    return frozenset(result)

def apply_permutation(x, p):
    y = 0
    for i, j in enumerate(p):
        if (x >> i) & 1:
            y |= 1 << j
    return y

def image(subspace, p):
    return frozenset(apply_permutation(x, p) for x in subspace)

def dimension(subspace):
    # Every enumerated subspace has size 2^k, checked below.
    return (len(subspace) - 1).bit_length()

# Start with {(0)} and repeatedly adjoin one vector. Repeat to a fixed point.
subspaces = {frozenset({0})}
changed = True
while changed:
    changed = False
    for s in list(subspaces):
        for x in range(1, 64):
            if x not in s:
                t = span(set(s) | {x})
                if t not in subspaces:
                    subspaces.add(t)
                    changed = True
assert len(subspaces) == 2825
assert all(len(s) == 1 << dimension(s) for s in subspaces)

# The ten forbidden nonzero vectors: all nonzero vectors of V and w1,w2,w3.
R = set(range(1, 8)) | {8, 16, 32}
assert len(R) == 10
valid = {s for s in subspaces if s.isdisjoint(R)}
valid_by_dim = Counter(dimension(s) for s in valid)
assert dict(sorted(valid_by_dim.items())) == {0: 1, 1: 53, 2: 379, 3: 343}
assert sum(valid_by_dim.values()) == 776

I = list(range(6))
A = [1, 0, 2, 3, 4, 5]       # a swaps v1,v2
B = [0, 1, 2, 4, 3, 5]       # b swaps w1,w2
AB = [B[A[i]] for i in range(6)]
group = [('I', I), ('A', A), ('B', B), ('AB', AB)]

# Verify a^2=b^2=1 and ab=ba on every vector, and verify R is invariant.
for x in range(64):
    assert apply_permutation(apply_permutation(x, A), A) == x
    assert apply_permutation(apply_permutation(x, B), B) == x
    assert apply_permutation(apply_permutation(x, A), B) == apply_permutation(x, AB)
    assert apply_permutation(apply_permutation(x, B), A) == apply_permutation(x, AB)
for _, p in group:
    assert {apply_permutation(x, p) for x in R} == R

# Numbers of valid subspaces fixed by each group element, indexed by dimension.
fixed = {
    name: Counter(dimension(s) for s in valid if image(s, p) == s)
    for name, p in group
}
expected_fixed = {
    'I': {0: 1, 1: 53, 2: 379, 3: 343},
    'A': {0: 1, 1: 25, 2: 79, 3: 27},
    'B': {0: 1, 1: 23, 2: 71, 3: 49},
    'AB': {0: 1, 1: 11, 2: 27, 3: 21},
}
assert {name: dict(fixed[name]) for name in fixed} == expected_fixed

# Burnside's lemma in each dimension.
orbit_counts = {}
for d in range(4):
    numerator = sum(fixed[name][d] for name, _ in group)
    assert numerator % 4 == 0
    orbit_counts[d] = numerator // 4
assert [orbit_counts[d] for d in range(4)] == [1, 28, 139, 110]
assert sum(orbit_counts.values()) == 278

# Independently partition the valid subspaces into actual G-orbits.
unseen = set(valid)
orbits = []
while unseen:
    s = min(unseen)
    orbit = {image(s, p) for _, p in group}
    assert orbit <= valid and s in orbit
    orbits.append(orbit)
    unseen -= orbit
assert len(orbits) == 278
actual_by_dim = Counter(dimension(next(iter(o))) for o in orbits)
assert [actual_by_dim[d] for d in range(4)] == [1, 28, 139, 110]
assert set(actual_by_dim) == {0, 1, 2, 3}
assert sum(len(o) for o in orbits) == 776
assert dict(sorted(Counter(len(o) for o in orbits).items())) == {1: 40, 2: 108, 4: 130}

result = {
    'valid_subspaces_by_dimension': dict(sorted(valid_by_dim.items())),
    'fixed_subspaces_by_dimension': {name: dict(sorted(fixed[name].items())) for name, _ in group},
    'burnside_numerators_by_dimension': {str(d): sum(fixed[name][d] for name, _ in group) for d in range(4)},
    'orbits_by_dimension': {str(d): orbit_counts[d] for d in range(4)},
    'total_orbits': sum(orbit_counts.values()),
    'orbit_size_distribution': {str(k): v for k, v in sorted(Counter(len(o) for o in orbits).items())}
}
print('RESULT: ' + json.dumps(result, sort_keys=True))