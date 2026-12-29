import itertools
import json
from collections import Counter

# Exact finite verification. A vector of F_2^6 is an integer mask; XOR is addition.
def vector(J, I):
    """The mask of v_{J,I}, directly from the statement."""
    J = set(J)
    I = set(I)
    mask = 0
    for k in (J & set(range(1, 6))) ^ I:
        mask ^= 1 << (k - 1)
    if 6 in J:
        mask ^= 1 << 5
    return mask

pairs = [
    (J, I, vector(J, I))
    for J in itertools.combinations(range(1, 7), 4)
    for I in itertools.combinations(range(1, 6), 4)
]
assert len(pairs) == 75
assert len({J for J, I, v in pairs}) == 15
assert len({I for J, I, v in pairs}) == 5

# Enumerate every 3-dimensional subspace. If a,b,c are linearly independent,
# its closure has these eight elements. Conversely every 3-dimensional subspace
# has a basis triple, so this list is exhaustive.
subspaces = set()
for a, b, c in itertools.combinations(range(1, 64), 3):
    closure = frozenset((0, a, b, c, a ^ b, a ^ c, b ^ c, a ^ b ^ c))
    if len(closure) == 8:
        subspaces.add(closure)

# [6 choose 3]_2 = ((2^6-1)(2^5-1)(2^4-1))/((2^3-1)(2^2-1)(2^1-1)).
assert len(subspaces) == (63 * 31 * 15) // (7 * 3 * 1) == 1395

counts = []
for P in subspaces:
    count = sum(v in P for J, I, v in pairs)
    counts.append(count)
    assert count <= 26

maximum = max(counts)
assert maximum == 26
assert len(counts) == 1395
result = {
    "checked_subspaces": len(subspaces),
    "checked_pairs": len(pairs),
    "maximum_pairs_in_a_subspace": maximum,
    "number_attaining_maximum": counts.count(maximum),
    "count_histogram": sorted(Counter(counts).items()),
}
print("RESULT: " + json.dumps(result, sort_keys=True))