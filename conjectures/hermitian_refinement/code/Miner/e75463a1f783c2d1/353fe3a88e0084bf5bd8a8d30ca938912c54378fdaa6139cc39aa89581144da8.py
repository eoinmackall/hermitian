import itertools, json

# V and W are F_2^3; encode (v,w) by v + 8*w.
def span2(x, y):
    return frozenset((0, x, y, x ^ y))

vectors = range(8)
subspaces = {span2(x, y) for x in vectors for y in vectors if x != y and x != 0 and y != 0}
# The generator above also excludes many redundant pairs; add all pairs for completeness.
subspaces = {span2(x, y) for x in range(1, 64) for y in range(1, 64) if x != y}
assert len(subspaces) == 651

# All invertible F_2-linear maps V -> V, as images of the standard basis.
def independent3(cols):
    a, b, c = cols
    return a != 0 and b != 0 and a != b and c != 0 and c != a and c != b and c != (a ^ b)

def apply_matrix(cols, x):
    out = 0
    for j in range(3):
        if (x >> j) & 1:
            out ^= cols[j]
    return out

gls = []
for cols in itertools.permutations(vectors, 3):
    if independent3(cols):
        gls.append(cols)
assert len(gls) == 168

perms = list(itertools.permutations(range(3)))
def permute_w(w, p):
    out = 0
    for j in range(3):
        if (w >> j) & 1:
            out |= 1 << p[j]
    return out

def act(P, cols, p):
    out = set()
    for z in P:
        v, w = z & 7, z >> 3
        out.add(apply_matrix(cols, v) | (permute_w(w, p) << 3))
    return frozenset(out)

R = {v for v in range(1, 8)} | {8, 16, 32}
valid = {P for P in subspaces if not (set(P) & R)}
assert len(valid) == 379

unseen = set(valid)
orbits = []
while unseen:
    P = next(iter(unseen))
    orb = {act(P, cols, p) for cols in gls for p in perms}
    assert orb <= valid
    unseen -= orb
    orbits.append(orb)
assert len(orbits) == 8
sizes = sorted(map(len, orbits))
assert sizes == [1, 21, 21, 21, 21, 42, 126, 126]

# Check the eight displayed representatives against the computed orbits.
Q12 = (1, 2)
Q3 = (4, 3)       # e3, e1+e2
Qc = (3, 6)       # e1+e2, e2+e3

def graph(Q, a, b):
    q1, q2 = Q
    qs = (0, q1, q2, q1 ^ q2)
    phis = (0, a, b, a ^ b)
    return frozenset(phi | (q << 3) for phi, q in zip(phis, qs))

reps = [
    graph(Q12, 1, 1),
    graph(Q12, 1, 2),
    graph(Q3, 1, 0),
    graph(Q3, 1, 1),
    graph(Q3, 1, 2),
    graph(Qc, 0, 0),
    graph(Qc, 1, 0),
    graph(Qc, 1, 2),
]
assert all(P in valid for P in reps)
rep_orbits = []
for P in reps:
    matches = [i for i, orb in enumerate(orbits) if P in orb]
    assert len(matches) == 1
    rep_orbits.append(matches[0])
assert len(set(rep_orbits)) == 8
ordered_sizes = [len(orbits[i]) for i in rep_orbits]
assert ordered_sizes == [21, 126, 21, 21, 126, 1, 21, 42]

print('RESULT: ' + json.dumps({'subspaces': len(subspaces), 'valid': len(valid), 'orbit_count': len(orbits), 'ordered_sizes': ordered_sizes, 'sorted_sizes': sizes}))
