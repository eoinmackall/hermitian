import itertools, json
from collections import Counter

# Vectors are bitmasks on coordinates 1,...,6.
def vec(coords):
    return sum(1 << (i-1) for i in coords)

def weight(x):
    return x.bit_count()

pairs = []
for J in itertools.combinations(range(1,7), 4):
    Jset = set(J)
    for I in itertools.combinations(range(1,6), 4):
        Iset = set(I)
        support = (Jset & set(range(1,6))) ^ Iset
        if 6 in Jset:
            support.add(6)
        pairs.append(((Jset, Iset), vec(support)))

assert len(pairs) == 75
counts = Counter(x for _, x in pairs)

def m(x):
    if x == 0:
        return 0
    w = weight(x)
    e6 = (x >> 5) & 1
    if w == 2 and not e6:
        return 2
    if w == 2 and e6:
        return 4
    if w == 4 and e6:
        return 3
    return 0

assert all(counts.get(x,0) == m(x) for x in range(1,64))
assert sum(m(x) for x in range(1,64)) == 70

# Enumerate every 2-dimensional subspace {0,a,b,a^b} over F_2.
subspaces = set()
for a in range(1,64):
    for b in range(1,64):
        if a != b:
            P = frozenset((0,a,b,a^b))
            if len(P) == 4:
                subspaces.add(P)
assert len(subspaces) == 651
for P in subspaces:
    N = sum(x in P for _, x in pairs)
    RHS = 5 + sum(m(x) for x in P if x != 0)
    assert N == RHS

by_type = Counter()
for x,n in counts.items():
    by_type[(weight(x), (x>>5)&1)] += n
print("RESULT: " + json.dumps({
    "pair_count": len(pairs),
    "subspace_count": len(subspaces),
    "nonzero_vector_multiplicities": {str(x): counts.get(x,0) for x in sorted(counts)},
    "total_by_weight_and_e6": {str(k): v for k,v in sorted(by_type.items())},
    "all_checks_passed": True
}, sort_keys=True))