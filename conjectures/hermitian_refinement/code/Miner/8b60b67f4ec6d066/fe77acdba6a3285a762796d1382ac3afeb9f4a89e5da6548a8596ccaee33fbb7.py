import itertools, json

# Exact bit-mask arithmetic in F_2^6; bit i-1 is e_i.
def bit(i):
    return 1 << (i - 1)

def vec(inds, with6=False):
    m = 0
    for i in inds:
        m ^= bit(i)
    if with6:
        m ^= bit(6)
    return m

E = range(64)
W = {m for m in E if not (m & bit(6))}
e6 = bit(6)

# The 75 pairs (J,I), both of size four.
pairs = []
for Jt in itertools.combinations(range(1, 7), 4):
    J = set(Jt)
    for It in itertools.combinations(range(1, 6), 4):
        I = set(It)
        D = (J & set(range(1, 6))) ^ I
        v = vec(D, with6=(6 in J))
        pairs.append(v)
assert len(pairs) == 75

# All two-dimensional subspaces, each stored canonically as a sorted tuple.
planes = set()
for a in range(1, 64):
    for b in range(a + 1, 64):
        P = tuple(sorted((0, a, b, a ^ b)))
        planes.add(P)
assert len(planes) == 651

def eligible(P):
    return e6 not in P and not all(m in W for m in P)

def N(P):
    ps = set(P)
    return sum(v in ps for v in pairs)

eligible_planes = [P for P in planes if eligible(P)]
assert len(eligible_planes) == 465

dist = {}
for P in eligible_planes:
    n = N(P)
    dist[n] = dist.get(n, 0) + 1
expected_dist = {5:50, 7:70, 8:150, 9:80, 10:10, 11:15, 12:20, 13:30, 14:30, 15:10}
assert dist == expected_dist, (dist, expected_dist)
nine = [P for P in eligible_planes if N(P) == 9]
assert len(nine) == 80

# S_5 action on bit masks.
perms = list(itertools.permutations(range(1, 6)))
assert len(perms) == 120

def permute_vector(m, p):
    out = m & bit(6)
    for i in range(1, 6):
        if m & bit(i):
            out ^= bit(p[i - 1])
    return out

def permute_plane(P, p):
    return tuple(sorted(permute_vector(m, p) for m in P))

def orbit(P):
    return {permute_plane(P, p) for p in perms}

remaining = set(nine)
orbits = []
while remaining:
    P = min(remaining)
    O = orbit(P)
    assert O <= set(nine)
    orbits.append(O)
    remaining -= O
assert len(orbits) == 5
orbit_sizes = sorted(len(O) for O in orbits)
assert orbit_sizes == [5, 5, 20, 20, 30]

reps = [
    (vec([1,2,3]), vec([1], with6=True)),
    (vec([1,2,3]), vec([4], with6=True)),
    (vec([1]), vec([2], with6=True)),
    (vec([1,2,3,4,5]), vec([1], with6=True)),
    (vec([1,2,3,4]), vec([5], with6=True)),
]
rep_info = []
for a, b in reps:
    P = tuple(sorted((0, a, b, a ^ b)))
    assert len(P) == 4 and eligible(P) and N(P) == 9
    O = orbit(P)
    assert O in orbits
    rep_info.append(len(O))
assert rep_info == [30, 20, 20, 5, 5], rep_info

# Verify the multiplicity formula used in the analytic proof for every eligible plane.
def support_size(m):
    return (m & (bit(6)-1)).bit_count()

for P in eligible_planes:
    nz = [m for m in P if m]
    w = [m for m in nz if m in W]
    assert len(w) == 1
    w = w[0]
    outside = [m for m in nz if m not in W]
    assert len(outside) == 2
    n1 = sum(support_size(m) == 1 for m in outside)
    n3 = sum(support_size(m) == 3 for m in outside)
    formula = 5 + 2*(support_size(w) == 2) + 4*n1 + 3*n3
    assert N(P) == formula, (P, N(P), formula)

result = {
    "eligible_planes": len(eligible_planes),
    "N_distribution": dict(sorted(dist.items())),
    "N9_planes": len(nine),
    "orbit_sizes": orbit_sizes,
    "representative_orbit_sizes_in_target_order": rep_info,
}
print("RESULT: " + json.dumps(result, sort_keys=True))