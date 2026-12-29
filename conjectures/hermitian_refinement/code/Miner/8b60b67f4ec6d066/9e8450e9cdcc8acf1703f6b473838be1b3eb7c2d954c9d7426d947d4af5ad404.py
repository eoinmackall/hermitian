import itertools, json

# Nonzero vectors of F_2^5, encoded by 5-bit integers; bit i is the coefficient of e_{i+1}.
vectors = range(1, 32)

def span2(a, b):
    return frozenset((a, b, a ^ b))

# Every 2-dimensional Q has exactly three nonzero vectors {a,b,a+b}.
subspaces = {span2(a, b) for a, b in itertools.combinations(vectors, 2)}

# All permutations of the standard basis, as functions on 5-bit vectors.
def permute_v(v, p):
    out = 0
    for i in range(5):
        if (v >> i) & 1:
            out |= 1 << p[i]
    return out

def permute_Q(Q, p):
    return frozenset(permute_v(v, p) for v in Q)

perms = list(itertools.permutations(range(5)))
remaining = set(subspaces)
orbits = []
while remaining:
    Q = min(remaining, key=lambda X: sorted(X))
    orbit = {permute_Q(Q, p) for p in perms}
    assert orbit <= remaining
    remaining -= orbit
    orbits.append(orbit)

# The ten displayed generators, each written as a pair of 5-bit vectors.
def enc(*bits):
    # bits are 1-based standard-basis indices, added modulo 2.
    v = 0
    for i in bits:
        v ^= 1 << (i - 1)
    return v

reps = [
    span2(enc(1), enc(2)),
    span2(enc(1), enc(2, 3)),
    span2(enc(1, 2), enc(2, 3)),
    span2(enc(1), enc(2, 3, 4)),
    span2(enc(1, 2), enc(3, 4)),
    span2(enc(1, 2), enc(2, 3, 4)),
    span2(enc(1), enc(2, 3, 4, 5)),
    span2(enc(1, 2), enc(3, 4, 5)),
    span2(enc(1, 2), enc(1, 3, 4, 5)),
    span2(enc(1, 2, 3), enc(1, 4, 5)),
]

# Locate each displayed representative's orbit and record its size.
rep_orbits = []
for Q in reps:
    assert len(Q) == 3 and 0 not in Q
    matches = [k for k, orbit in enumerate(orbits) if Q in orbit]
    assert len(matches) == 1
    rep_orbits.append(matches[0])
assert len(set(rep_orbits)) == 10
sizes = [len(orbits[k]) for k in rep_orbits]
expected = [10, 30, 10, 20, 15, 30, 5, 10, 10, 15]
assert len(subspaces) == 155
assert len(orbits) == 10
assert sizes == expected
assert sum(sizes) == 155

result = {
    "number_of_2D_subspaces": len(subspaces),
    "number_of_orbits": len(orbits),
    "orbit_sizes_in_displayed_representative_order": sizes,
    "sum_orbit_sizes": sum(sizes),
}
print("RESULT: " + json.dumps(result, sort_keys=True))