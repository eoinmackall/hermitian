import itertools, json
from collections import defaultdict

# Encode a vector in F_2^6 by its 6-bit mask; bit k-1 corresponds to e_k.
pair_vectors = []
for J_tuple in itertools.combinations(range(1, 7), 4):
    J = set(J_tuple)
    for I_tuple in itertools.combinations(range(1, 6), 4):
        I = set(I_tuple)
        symmetric_difference = (J & set(range(1, 6))).symmetric_difference(I)
        mask = sum(1 << (k - 1) for k in symmetric_difference)
        if 6 in J:
            mask ^= 1 << 5
        pair_vectors.append((J_tuple, I_tuple, mask))
assert len(pair_vectors) == 75
assert sum(mask == 0 for _, _, mask in pair_vectors) == 5

multiplicity = defaultdict(int)
for _, _, mask in pair_vectors:
    multiplicity[mask] += 1

# Each 2-dimensional subspace is recorded by its sorted triple of nonzero masks.
subspaces = set()
for a in range(1, 64):
    for b in range(a + 1, 64):
        c = a ^ b
        if c != 0 and c != a and c != b:
            subspaces.add(tuple(sorted((a, b, c))))
assert len(subspaces) == 651  # Gaussian binomial coefficient [6 choose 2]_2.

solutions = set()
counts = {}
for triple in subspaces:
    count = sum(multiplicity[mask] for mask in (0,) + triple)
    counts[triple] = count
    if count == 15:
        solutions.add(triple)

# The ten subspaces predicted by the conclusion, one for each i<j in {1,...,5}.
expected = set()
for i, j in itertools.combinations(range(1, 6), 2):
    ei = 1 << (i - 1)
    ej = 1 << (j - 1)
    e6 = 1 << 5
    expected.add(tuple(sorted((ei ^ ej, ei ^ e6, ej ^ e6))))
assert len(expected) == 10
assert solutions == expected
assert all(counts[triple] == 15 for triple in expected)
assert all(multiplicity[0] == 5 for _ in [0])

result = {
    "pair_count": len(pair_vectors),
    "subspace_count": len(subspaces),
    "solution_count": len(solutions),
    "solutions": sorted(solutions),
}
print("RESULT: " + json.dumps(result, sort_keys=True))