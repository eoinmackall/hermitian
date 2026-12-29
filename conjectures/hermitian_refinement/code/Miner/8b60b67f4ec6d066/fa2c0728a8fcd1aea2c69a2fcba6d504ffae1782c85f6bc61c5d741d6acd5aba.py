import itertools, json

# Vectors are integers with bit i-1 representing coefficient of e_i.
U = range(1, 6)
pairs = []
for J in itertools.combinations(range(1, 7), 4):
    for I in itertools.combinations(U, 4):
        Jset, Iset = set(J), set(I)
        sym = sorted((Jset & set(U)) ^ Iset)
        v = sum(1 << (i-1) for i in sym)
        if 6 in Jset:
            v |= 1 << 5
        pairs.append((J, I, v))
assert len(pairs) == 75
assert len({v for _, _, v in pairs}) == 26

# Enumerate all 3-dimensional subspaces by reduced row echelon bases.
# A basis in RREF has pivot columns p1<p2<p3; all other entries are free.
def rref_bases():
    for pivots in itertools.combinations(range(6), 3):
        free = [c for c in range(6) if c not in pivots]
        # In RREF, row r has zero before its pivot.  Thus its only
        # arbitrary entries are in free columns to the right of the pivot.
        positions = [(r, q) for r, p in enumerate(pivots)
                     for q, f in enumerate(free) if f > p]
        for bits in range(1 << len(positions)):
            rows = [1 << p for p in pivots]
            for k, (r, q) in enumerate(positions):
                if (bits >> k) & 1:
                    rows[r] |= 1 << free[q]
            # Every RREF basis, and only RREF bases, occurs exactly once.
            yield tuple(rows)

def subspace(rows):
    out = {0}
    for x in rows:
        out |= {y ^ x for y in list(out)}
    assert len(out) == 8
    return frozenset(out)

subspaces = {subspace(rows) for rows in rref_bases()}
assert len(subspaces) == 1395, len(subspaces)
counts = []
for P in subspaces:
    n = sum(v in P for _, _, v in pairs)
    counts.append(n)
from collections import Counter
hist = Counter(counts)
assert 22 not in hist
print('distinct vectors:', len({v for _,_,v in pairs}))
print('subspaces:', len(subspaces))
print('count histogram:', sorted(hist.items()))
print('min, max:', min(counts), max(counts))
print('RESULT: ' + json.dumps({'subspaces': len(subspaces), 'count_22_found': hist[22], 'histogram': sorted(hist.items())}, sort_keys=True))