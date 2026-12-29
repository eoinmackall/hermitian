import itertools, json

# Coordinates: x1,x2 in Z/4; eta1,u1,eta2,u2,x1p,x2p,y1p,y2p in F2.
points = list(itertools.product(range(4), range(4), range(2), range(2), range(2), range(2), range(2), range(2), range(2), range(2)))

def T(g):
    x1,x2,e1,u1,e2,u2,x1p,x2p,y1p,y2p = g
    return (x2,x1,e2,u2,e1,u1,x2p,x1p,y2p,y1p)

def in_S(g):
    x1,x2,e1,u1,e2,u2,x1p,x2p,y1p,y2p = g
    eps = (x1 % 2, x2 % 2)
    eps = (eps[0], eps[1], (eps[0] + eps[1]) % 2)
    eta = (e1, e2, (e1 + e2) % 2)
    return any(eps[i] == 0 and eta[i] == 0 for i in range(3))

S = [g for g in points if in_S(g)]
assert len(points) == 4096
assert all(T(T(g)) == g for g in points)
assert all(in_S(T(g)) == in_S(g) for g in points)
fixed = [g for g in S if T(g) == g]
# Explicitly pair all nonfixed points of S and count orbits.
remaining = set(S)
orbits = []
while remaining:
    g = next(iter(remaining))
    orbit = {g, T(g)}
    assert orbit <= remaining
    orbits.append(orbit)
    remaining -= orbit
assert len(orbits) == (len(S) + len(fixed)) // 2
# Parity-class counts: (eps1,eps2) -> number of (x1,x2,eta1,eta2) in S.
parity_counts = {}
for g in S:
    key = (g[0] % 2, g[1] % 2)
    parity_counts[key] = parity_counts.get(key, 0) + 1
# Each key also includes the six unrestricted bits, hence divide by 64.
parity_counts = {str(k): v // 64 for k,v in sorted(parity_counts.items())}
result = {
    "|G|": len(points),
    "|S|": len(S),
    "|Fix_T(S)|": len(fixed),
    "orbits": len(orbits),
    "A_eta_counts_by_parity": parity_counts,
}
print("RESULT: " + json.dumps(result, sort_keys=True))