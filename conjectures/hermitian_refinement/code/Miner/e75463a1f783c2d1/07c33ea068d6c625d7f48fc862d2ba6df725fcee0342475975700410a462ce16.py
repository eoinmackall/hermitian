import json
from itertools import product

# Bits are represented as integers modulo 2; x,y,x',y' coordinates as appropriate.
def neg_gamma(g):
    eps, eta, x, y, xp, yp = g
    return ((-eps) % 2, (-eta) % 2, (-x) % 4, (-y) % 4, (-xp) % 2, (-yp) % 2)

def T(triple):
    g1, g2, g3 = triple
    return (g2, g1, neg_gamma(g3))

def in_P(triple):
    g1, g2, g3 = triple
    e1, n1, x1, y1, xp1, yp1 = g1
    e2, n2, x2, y2, xp2, yp2 = g2
    e3, n3, x3, y3, xp3, yp3 = g3
    if (e3 - e1 - e2) % 2 != 0: return False
    if (n3 - n1 - n2) % 2 != 0: return False
    if (x3 - x1 + x2) % 4 != 0: return False
    if (y3 - y1 + y2) % 4 != 0: return False
    if (xp3 - xp1 + xp2) % 2 != 0: return False
    if (yp3 - yp1 + yp2) % 2 != 0: return False
    for e, n, x, y, xp, yp in triple:
        if (x - e) % 2 != 0 or y % 2 != 0: return False
    return True

total_fibers = 0
all_counts = []
for a, b, c, d in product(range(2), repeat=4):
    # gamma1 and gamma2 have these common bits; gamma3's bits are determined by P.
    gammas = []
    for x in range(4):
        for y in range(4):
            if (x-a) % 2 == 0 and y % 2 == 0:
                gammas.append((a,b,x,y,c,d))
    assert len(gammas) == 4
    fiber = []
    for g1 in gammas:
        for g2 in gammas:
            g3 = (0,0,(g1[2]-g2[2])%4,(g1[3]-g2[3])%4,0,0)
            triple = (g1,g2,g3)
            if in_P(triple):
                fiber.append(triple)
    total_fibers += len(fiber) == 16
    assert len(fiber) == 16
    assert all(T(t) in fiber for t in fiber)
    assert all(T(T(t)) == t for t in fiber)
    fixed = {t for t in fiber if T(t) == t}
    assert len(fixed) == 4
    assert all(g1 == g2 and g3 == (0,0,0,0,0,0) for g1,g2,g3 in fixed)
    expected_fixed = {(g,g,(0,0,0,0,0,0)) for g in gammas}
    assert fixed == expected_fixed
    unseen = set(fiber)
    orbit_sizes = []
    while unseen:
        t = next(iter(unseen))
        orbit = {t, T(t)}
        assert orbit <= unseen
        unseen -= orbit
        orbit_sizes.append(len(orbit))
    assert len(orbit_sizes) == 10
    assert sorted(orbit_sizes) == [1]*4 + [2]*6
    all_counts.append((len(fiber),len(fixed),len(orbit_sizes)))

result = {"fibers_checked": total_fibers, "counts": sorted(set(all_counts))}
print("RESULT: " + json.dumps(result, sort_keys=True))
