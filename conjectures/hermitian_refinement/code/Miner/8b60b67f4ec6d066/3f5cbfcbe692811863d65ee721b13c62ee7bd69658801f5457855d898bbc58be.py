import itertools, json

# Vectors of F_2^6 are bit masks; bit i represents e_(i+1).
def vector_from_indices(indices):
    x = 0
    for i in indices:
        x |= 1 << i
    return x

def plane_from_basis(a, b):
    return frozenset((0, a, b, a ^ b))

# Enumerate every 2-dimensional subspace exactly once as a set of four vectors.
planes = set()
nonzero = list(range(1, 1 << 6))
for a, b in itertools.combinations(nonzero, 2):
    if a != b:
        planes.add(plane_from_basis(a, b))
planes = sorted(planes, key=lambda p: sorted(p))
assert len(planes) == 651
assert all(len(p) == 4 and 0 in p for p in planes)

six = {0, 1, 2, 3, 4, 5}
five = {0, 1, 2, 3, 4}
Js = [tuple(J) for J in itertools.combinations(sorted(six), 4)]
Is = [tuple(I) for I in itertools.combinations(sorted(five), 4)]
assert len(Js) == 15 and len(Is) == 5

vectors = []
for J in Js:
    Jset = set(J)
    for I in Is:
        inds = (Jset & five) ^ set(I)
        inds = set(inds)
        if 5 in Jset:
            inds.add(5)
        vectors.append(vector_from_indices(inds))
assert len(vectors) == 75

counts = {p: sum(v in p for v in vectors) for p in planes}
selected = {p for p in planes if counts[p] == 14}
assert len(selected) == 30
assert set(counts.values()) <= set(range(76))

# S_5 acts by permuting the coordinates 0,...,4 and fixing coordinate 5.
def permute_vector(x, perm):
    y = 0
    for i in range(5):
        if (x >> i) & 1:
            y |= 1 << perm[i]
    if (x >> 5) & 1:
        y |= 1 << 5
    return y

def permute_plane(p, perm):
    return frozenset(permute_vector(x, perm) for x in p)

perms = list(itertools.permutations(range(5)))
assert len(perms) == 120
representative = plane_from_basis(vector_from_indices((0, 1)), vector_from_indices((2, 5)))
assert representative in selected
assert counts[representative] == 14
orbit = {permute_plane(representative, perm) for perm in perms}
assert len(orbit) == 30
assert orbit <= selected
assert orbit == selected

# Independent stabilizer check: exactly 120/30 = 4 permutations fix the representative.
stabilizer_size = sum(permute_plane(representative, perm) == representative for perm in perms)
assert stabilizer_size == 4

# Record count distribution as a diagnostic, without using it as the proof.
distribution = {}
for p in planes:
    distribution[counts[p]] = distribution.get(counts[p], 0) + 1

result = {
    "number_of_planes": len(planes),
    "number_of_selected_planes": len(selected),
    "representative_sorted_vectors": sorted(representative),
    "representative_pair_count": counts[representative],
    "representative_orbit_size": len(orbit),
    "representative_stabilizer_size": stabilizer_size,
    "orbit_equals_selected": orbit == selected,
    "pair_count_distribution": dict(sorted(distribution.items())),
}
print("RESULT: " + json.dumps(result, sort_keys=True))