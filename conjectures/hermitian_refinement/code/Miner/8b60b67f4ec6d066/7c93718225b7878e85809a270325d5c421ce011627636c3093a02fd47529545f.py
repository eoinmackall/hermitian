import itertools, json

# Vectors are bit masks on e_1,...,e_6; e_6 has bit 5 (value 32).
E6 = 32
W_MASK = 31
subsets5 = list(itertools.combinations(range(5), 4))
subsets6 = list(itertools.combinations(range(6), 4))

def mask(bits):
    return sum(1 << i for i in bits)

# All pairs (J,I), with both J and I of size four.
pairs = []
for J in subsets6:
    K = mask(set(J) & set(range(5)))
    base = mask([5] if 5 in J else [])
    for I in subsets5:
        v = K ^ mask(I) ^ base
        pairs.append(v)
assert len(pairs) == 75

# Enumerate each two-dimensional subspace once.
planes = set()
for a in range(1, 64):
    for b in range(a + 1, 64):
        planes.add(frozenset((0, a, b, a ^ b)))
assert len(planes) == 651

eligible = {p for p in planes if E6 not in p and any(not (x & E6 == 0) for x in p)}
assert len(eligible) == 465

def count_N(p):
    return sum(v in p for v in pairs)

N = {p: count_N(p) for p in eligible}
n8 = {p for p in eligible if N[p] == 8}
assert len(n8) == 150

# S_5 action on bit masks: permute the five W-coordinates and fix e_6.
perms = list(itertools.permutations(range(5)))
def transform(x, perm):
    y = x & E6
    for i in range(5):
        if x & (1 << i):
            y |= 1 << perm[i]
    return y

def transform_plane(p, perm):
    return frozenset(transform(x, perm) for x in p)

def orbit(p):
    return {transform_plane(p, perm) for perm in perms}

def canonical(p):
    return min(orbit(p), key=lambda q: tuple(sorted(q)))

reps = [
    frozenset((0, mask([0,1,2,3,4]), mask([0,1,2,5]), mask([0,1,2,3,4]) ^ mask([0,1,2,5]))),
    frozenset((0, mask([1,2,3]), mask([0,1,2,5]), mask([1,2,3]) ^ mask([0,1,2,5]))),
    frozenset((0, mask([2]), mask([0,1,2,5]), mask([2]) ^ mask([0,1,2,5]))),
    frozenset((0, mask([2,3,4]), mask([0,1,2,5]), mask([2,3,4]) ^ mask([0,1,2,5]))),
    frozenset((0, mask([3]), mask([0,1,2,5]), mask([3]) ^ mask([0,1,2,5]))),
]
expected_sizes = [10, 60, 30, 30, 20]
rep_orbits = []
for i, r in enumerate(reps):
    assert r in eligible
    assert N[r] == 8
    o = orbit(r)
    assert o <= n8
    assert len(o) == expected_sizes[i]
    rep_orbits.append(frozenset(o))

# The five displayed orbits are disjoint and exhaust all N(P)=8 planes.
assert len(set.union(*map(set, rep_orbits))) == 150
assert set.union(*map(set, rep_orbits)) == n8
for i in range(5):
    for j in range(i):
        assert rep_orbits[i].isdisjoint(rep_orbits[j])

# Independently group all N=8 planes into orbits and compare canonical reps.
groups = {}
for p in n8:
    groups.setdefault(canonical(p), set()).add(p)
assert len(groups) == 5
assert sorted(len(g) for g in groups.values()) == sorted(expected_sizes)
assert set.union(*groups.values()) == n8

result = {
    "eligible_planes": len(eligible),
    "N8_planes": len(n8),
    "representative_N": [N[r] for r in reps],
    "representative_orbit_sizes": [len(o) for o in rep_orbits],
    "distinct_orbit_count": len(groups),
}
print("RESULT: " + json.dumps(result, sort_keys=True))