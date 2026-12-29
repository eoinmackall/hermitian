import itertools, json
from collections import Counter

# Bit k-1 is the coordinate of e_k.  The integer 0 is the zero vector.
pairs = []
for J in itertools.combinations(range(1, 7), 4):
    A = set(J) & set(range(1, 6))
    for I in itertools.combinations(range(1, 6), 4):
        D = A.symmetric_difference(set(I))
        v = sum(1 << (k - 1) for k in D)
        if 6 in J:
            v |= 1 << 5
        pairs.append((J, I, v))
assert len(pairs) == 75
assert sum(v == 0 for _, _, v in pairs) == 5

# A 2-dimensional F_2-subspace is determined by its three nonzero vectors
# {a,b,a+b}.  Generating all such triples therefore enumerates every P once.
subspaces = set()
for a, b in itertools.combinations(range(1, 64), 2):
    c = a ^ b                         # addition in F_2^6
    assert c != 0 and c != a and c != b
    subspaces.add(tuple(sorted((a, b, c))))
assert len(subspaces) == 651

# Count all pairs, including those with v=0 (the zero vector lies in every P).
count15 = []
distribution = Counter()
for nonzero in sorted(subspaces):
    P = set(nonzero) | {0}
    n = sum(v in P for _, _, v in pairs)
    distribution[n] += 1
    if n == 15:
        count15.append(nonzero)

# These are precisely span{e_i+e_j,e_i+e_6}, for 1<=i<j<=5.
expected = []
for i, j in itertools.combinations(range(1, 6), 2):
    a = (1 << (i - 1)) | (1 << (j - 1))
    b = (1 << (i - 1)) | (1 << 5)
    expected.append(tuple(sorted((a, b, a ^ b))))
expected.sort()
count15.sort()
assert count15 == expected
assert len(count15) == 10

result = {
    'pair_count': len(pairs),
    'subspace_count': len(subspaces),
    'count_distribution_including_zero': sorted(distribution.items()),
    'count15_subspaces': [list(x) for x in count15],
}
print('RESULT: ' + json.dumps(result, sort_keys=True))