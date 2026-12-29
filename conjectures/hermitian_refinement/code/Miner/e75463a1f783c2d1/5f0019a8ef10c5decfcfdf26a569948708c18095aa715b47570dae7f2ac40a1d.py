import itertools
import json

# A vector (v,w) in E is the integer v + 8*w, where v,w in {0,...,7}.
def span(generators):
    """The F_2-span of generators, as a frozenset of vector masks."""
    P = {0}
    for x in generators:
        P |= {x ^ y for y in list(P)}
    return frozenset(P)

# Exhaustively enumerate all subspaces, one dimension at a time.  If P has
# dimension d and x is not in P, then P union (x+P) has dimension d+1.
levels = {0: {frozenset({0})}}
for d in range(6):
    next_level = set()
    for P in levels[d]:
        for x in range(1, 64):
            if x not in P:
                Q = frozenset(P | {x ^ y for y in P})
                assert len(Q) == 2 * len(P)
                next_level.add(Q)
    levels[d + 1] = next_level
all_spaces = set().union(*levels.values())
assert [len(levels[d]) for d in range(7)] == [1, 63, 651, 1395, 651, 63, 1]
assert len(all_spaces) == 2825

# The ten forbidden nonzero vectors.
R = frozenset(list(range(1, 8)) + [8, 16, 32])
allowed = {P for P in all_spaces if not (P & R)}
allowed_by_dim = {
    d: sum(1 for P in allowed if len(P) == 2**d) for d in range(7)
}
assert allowed_by_dim == {0: 1, 1: 53, 2: 379, 3: 343, 4: 0, 5: 0, 6: 0}

# An ordered triple of column vectors gives an invertible linear map exactly
# when its span has eight elements.  Thus this enumerates all 168 elements of
# GL(3,2), each by its images of the three standard basis vectors.
gls = []
for cols in itertools.product(range(1, 8), repeat=3):
    if len(span(cols)) == 8:
        gls.append(cols)
assert len(gls) == 168

vactions = []
for cols in gls:
    action = []
    for v in range(8):
        z = 0
        for i in range(3):
            if (v >> i) & 1:
                z ^= cols[i]
        action.append(z)
    vactions.append(action)

# The six elements of S_3, with sigma sending e_i to e_{sigma(i)}.
wactions = []
for sigma in itertools.permutations(range(3)):
    action = []
    for w in range(8):
        z = 0
        for i in range(3):
            if (w >> i) & 1:
                z |= 1 << sigma[i]
        action.append(z)
    wactions.append(action)
assert len(wactions) == 6

# List every one of the 1008 group elements as a permutation of E.
group = [
    [va[x & 7] | (wa[x >> 3] << 3) for x in range(64)]
    for va in vactions for wa in wactions
]
assert len(group) == 1008
assert all(sorted(p) == list(range(64)) for p in group)

def transform(P, p):
    return frozenset(p[x] for x in P)

# Compute each orbit explicitly.  The lexicographically least sorted list of
# vector masks is a canonical representative; no sampling or randomness is used.
orbits = {}
reps_by_dim = {d: [] for d in range(4)}
for P in sorted(allowed, key=lambda Q: (len(Q), sorted(Q))):
    d = len(P).bit_length() - 1
    assert d <= 3  # This also asserts that no forbidden-avoiding subspace has dimension > 3.
    images = [transform(P, p) for p in group]
    rep = min(tuple(sorted(Q)) for Q in images)
    if rep in orbits:
        continue
    orbit = set(images)
    orbits[rep] = orbit
    reps_by_dim[d].append((rep, len(orbit)))

counts = {d: len(reps_by_dim[d]) for d in range(4)}
assert counts == {0: 1, 1: 5, 2: 8, 3: 4}
assert sum(counts.values()) == 18
assert set().union(*orbits.values()) == allowed
allowed_counts_0_to_3 = {d: allowed_by_dim[d] for d in range(4)}
orbit_size_sums = {
    d: sum(size for rep, size in reps_by_dim[d]) for d in range(4)
}
assert orbit_size_sums == allowed_counts_0_to_3

# A compact exact certificate: orbit sizes and one representative per orbit.
certificate = {}
for d in range(4):
    certificate[str(d)] = [
        {
            'orbit_size': size,
            'representative_vector_masks': list(rep),
        }
        for rep, size in sorted(reps_by_dim[d], key=lambda item: item[0])
    ]
print('allowed subspaces by dimension:', allowed_by_dim)
print('orbit counts by dimension:', counts)
print(json.dumps(certificate, sort_keys=True))
print('RESULT: ' + json.dumps({'orbit_counts': counts, 'allowed_counts': allowed_by_dim}, sort_keys=True))