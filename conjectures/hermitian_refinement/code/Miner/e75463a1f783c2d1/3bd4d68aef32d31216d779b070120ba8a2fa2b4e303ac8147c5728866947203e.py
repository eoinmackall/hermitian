import itertools, json

# Vectors of F_2^6 are bit masks; bit i-1 corresponds to e_i.
ALL = tuple(range(64))
E6 = 1 << 5

def subspace_from_basis(a, b):
    return tuple(sorted((0, a, b, a ^ b)))

# Each 2-dimensional subspace occurs three times, once per unordered basis pair.
subspaces = set()
for a, b in itertools.combinations(range(1, 64), 2):
    subspaces.add(subspace_from_basis(a, b))
subspaces = sorted(subspaces)
assert len(subspaces) == 651

# The 75 pairs occur in the list even when their associated vectors coincide.
pair_vectors = []
for J in itertools.combinations(range(1, 7), 4):
    Jset = set(J)
    A = Jset & set(range(1, 6))
    for I in itertools.combinations(range(1, 6), 4):
        Iset = set(I)
        D = A ^ Iset
        v = sum(1 << (j - 1) for j in D)
        if 6 in Jset:
            v |= E6
        pair_vectors.append(v)
assert len(pair_vectors) == 75

def N(P):
    Pset = set(P)
    return sum(v in Pset for v in pair_vectors)

def admissible(P):
    Pset = set(P)
    return E6 not in Pset and any((x & E6) != 0 for x in Pset)

candidates = [P for P in subspaces if admissible(P)]
solutions = sorted(P for P in candidates if N(P) == 9)
assert len(candidates) == 465
assert len(solutions) == 80

# Permutation action on masks; permutations are tuples giving images of 1,...,5.
def act_vector(x, perm):
    y = x & E6
    for i in range(5):
        if (x >> i) & 1:
            y |= 1 << perm[i]
    return y

def act_subspace(P, perm):
    return tuple(sorted(act_vector(x, perm) for x in P))

perms = list(itertools.permutations(range(5)))

def orbit(P):
    return {act_subspace(P, perm) for perm in perms}

# Check the five displayed representatives and their claimed orbits.
reps = [
    subspace_from_basis(1, (1 << 1) | E6),
    subspace_from_basis((1 << 0) | (1 << 1) | (1 << 2), (1 << 0) | E6),
    subspace_from_basis((1 << 1) | (1 << 2) | (1 << 3), (1 << 0) | E6),
    subspace_from_basis((1 << 1) | (1 << 2) | (1 << 3) | (1 << 4), (1 << 0) | E6),
    subspace_from_basis(sum(1 << i for i in range(5)), (1 << 0) | E6),
]
expected_sizes = [20, 30, 20, 5, 5]
rep_data = []
used = set()
for P, expected_size in zip(reps, expected_sizes):
    assert P in solutions
    O = orbit(P)
    assert O <= set(solutions)
    assert len(O) == expected_size
    assert not (used & O)
    used |= O
    rep_data.append({"P": P, "N": N(P), "orbit_size": len(O)})
assert used == set(solutions)

# Independently group all solutions into S_5-orbits.
unseen = set(solutions)
all_orbits = []
while unseen:
    P = min(unseen)
    O = orbit(P)
    assert O <= unseen
    all_orbits.append(O)
    unseen -= O
assert len(all_orbits) == 5
assert sorted(map(len, all_orbits)) == [5, 5, 20, 20, 30]

result = {
    "subspaces": len(subspaces),
    "candidates": len(candidates),
    "solutions": len(solutions),
    "orbit_sizes_in_statement_order": expected_sizes,
    "representative_data": rep_data,
    "all_orbit_sizes_sorted": sorted(map(len, all_orbits)),
}
print("RESULT: " + json.dumps(result, sort_keys=True))