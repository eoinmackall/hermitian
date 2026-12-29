import itertools, json

# Ambient vector (x,y), x,y in F_2^3, encoded as x | (y << 3).
def gamma(x):
    a = x & 7
    b = (x >> 3) & 7
    # swap coordinates 1 and 2 in each triple (bits 0 and 1)
    def swap12(t):
        return ((t & 1) << 1) | ((t & 2) >> 1) | (t & 4)
    return swap12(a) | (swap12(b) << 3)

R = {(x, 0) for x in range(1, 8)} | {(0, y) for y in (1, 2, 4)}
R = {a | (b << 3) for a, b in R}

def closure(gens):
    S = {0}
    for g in gens:
        S |= {s ^ g for s in list(S)}
    return frozenset(S)

subspaces = {frozenset({0})}
for k in range(1, 4):
    for gens in itertools.combinations(range(1, 64), k):
        subspaces.add(closure(gens))

by_dim = {d: set() for d in range(4)}
for P in subspaces:
    # A subspace has 2^d elements iff its dimension is d.
    d = len(P).bit_length() - 1
    assert len(P) == 2**d
    if d <= 3:
        by_dim[d].add(P)

assert [len(by_dim[d]) for d in range(4)] == [1, 63, 651, 1395]
invariant_counts = []
avoid_counts = []
for d in range(4):
    invariant = {P for P in by_dim[d] if frozenset(map(gamma, P)) == P}
    assert all(0 in P for P in invariant)
    invariant_counts.append(len(invariant))
    good = {P for P in invariant if not (P & R)}
    avoid_counts.append(len(good))

assert avoid_counts == [1, 11, 27, 21], avoid_counts
print('R size:', len(R))
print('all subspace counts:', [len(by_dim[d]) for d in range(4)])
print('gamma-invariant counts:', invariant_counts)
print('gamma-invariant and R-avoiding counts:', avoid_counts)
print('RESULT: ' + json.dumps({'counts': avoid_counts, 'all_counts': [len(by_dim[d]) for d in range(4)], 'invariant_counts': invariant_counts}, sort_keys=True))