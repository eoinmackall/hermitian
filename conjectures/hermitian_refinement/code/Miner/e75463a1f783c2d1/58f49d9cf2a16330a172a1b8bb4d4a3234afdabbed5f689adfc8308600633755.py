import itertools, json

# Vectors in F_2^5 are bitmasks; bit i-1 corresponds to e_i.
def add(x, y):
    return x ^ y

def permute(x, p):
    # p is a tuple with p[i] = image of zero-based basis index i.
    y = 0
    for i in range(5):
        if (x >> i) & 1:
            y |= 1 << p[i]
    return y

def bitstring(x):
    return ''.join(str((x >> i) & 1) for i in range(5))

basis = [1 << i for i in range(5)]
e1 = basis[0]
e2 = basis[1]
e3 = basis[2]
e4 = basis[3]
e5 = basis[4]
Q = frozenset([0, e1, e2 ^ e3, e1 ^ e2 ^ e3])
assert len(Q) == 4

all_vectors = list(range(32))
assert all(add(x, y) in Q for x in Q for y in Q)

# Cosets, represented by their sorted bitmask tuples.
cosets = {}
for x in all_vectors:
    coset = frozenset(add(x, q) for q in Q)
    cosets.setdefault(coset, x)
cosets = list(cosets)
assert len(cosets) == 8
Q_coset = Q
assert Q_coset in cosets
nontrivial = [c for c in cosets if c != Q_coset]
assert len(nontrivial) == 7

# The stabilizer in S_5.
perms = list(itertools.permutations(range(5)))
H = []
for p in perms:
    image = frozenset(permute(q, p) for q in Q)
    if image == Q:
        H.append(p)
assert len(H) == 4
expected_H = [(0,1,2,3,4), (0,1,2,4,3), (0,2,1,3,4), (0,2,1,4,3)]
assert sorted(H) == expected_H

# Action of H on cosets.
def coset_of(x):
    return frozenset(add(x, q) for q in Q)

def action_coset(c, p):
    x = next(iter(c))
    return coset_of(permute(x, p))

for c in cosets:
    for p in H:
        assert action_coset(c, p) in cosets

# Compute connected components (orbits) of the H-action on nontrivial cosets.
unseen = set(nontrivial)
orbits = []
while unseen:
    seed = min(unseen, key=lambda c: bitstring(next(iter(c))))
    orbit = {seed}
    frontier = [seed]
    while frontier:
        c = frontier.pop()
        for p in H:
            d = action_coset(c, p)
            if d != Q_coset and d not in orbit:
                orbit.add(d)
                frontier.append(d)
                unseen.discard(d)
    unseen.discard(seed)
    orbits.append(orbit)

# Canonical vectors for output: lexicographically smallest coset representative.
def canonical(c):
    return min(c)

def fmt_vector(x):
    terms = [f'e{i+1}' for i in range(5) if (x >> i) & 1]
    return '+'.join(terms) if terms else '0'

orbit_data = []
for orbit in orbits:
    orbit_data.append({
        'size': len(orbit),
        'canonical_representative': fmt_vector(canonical(min(orbit, key=canonical))),
        'cosets': sorted(fmt_vector(canonical(c)) for c in orbit),
    })
orbit_data.sort(key=lambda d: (d['size'], d['canonical_representative']))

reps = [e4, e4 ^ e5, e2, e2 ^ e4, e2 ^ e4 ^ e5]
# Check the stated size and representative in the stated order by locating each rep's orbit.
stated_sizes = [2, 1, 1, 2, 1]
rep_checks = []
for r, size in zip(reps, stated_sizes):
    c = coset_of(r)
    matches = [o for o in orbits if c in o]
    assert len(matches) == 1
    assert len(matches[0]) == size
    rep_checks.append({'representative': fmt_vector(r), 'size': size,
                       'orbit_cosets': sorted(fmt_vector(canonical(x)) for x in matches[0])})

# Every nontrivial coset occurs exactly once, so these five orbits exhaust them.
covered = [c for o in orbits for c in o]
assert sorted(covered, key=lambda c: sorted(c)) == sorted(nontrivial, key=lambda c: sorted(c))
assert sorted(len(o) for o in orbits) == [1, 1, 1, 2, 2]

result = {
    'H': [tuple(i+1 for i in p) for p in sorted(H)],
    'nontrivial_coset_count': len(nontrivial),
    'orbits': orbit_data,
    'requested_orbit_checks_in_statement_order': rep_checks,
}
print('RESULT: ' + json.dumps(result, sort_keys=True))