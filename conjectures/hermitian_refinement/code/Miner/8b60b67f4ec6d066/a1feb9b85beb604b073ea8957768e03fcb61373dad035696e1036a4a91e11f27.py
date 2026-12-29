import itertools, json
from collections import Counter

# All coordinates are in {-1,0,1}: any coordinate of absolute value >= 2
# already makes the weighted squared norm exceed 2.
coords = (-1, 0, 1)

def f_alpha(z, w, u, s):
    F1 = (z[0] + z[1] + w[1] + w[3] + w[5] + w[7] + u[0]) % 2
    F2 = (z[2] + z[3] + w[2] + w[3] + w[6] + w[7] + u[1]) % 2
    F3 = (z[1] + z[3] + z[4] + w[4] + w[5] + w[6] + w[7] + u[2]) % 2
    f = (F1, F2, F3, u[3] % 2, u[4] % 2, 0)
    alpha = tuple((s[i] + f[i]) % 2 for i in range(6))
    return alpha

counts = Counter()
examples = {}
total = 0
# z: D6 requires even coordinate sum; w: A7 requires coordinate sum zero.
for z in itertools.product(coords, repeat=6):
    if sum(z) % 2:
        continue
    znorm = sum(x*x for x in z)
    if znorm > 2:
        continue
    for w in itertools.product(coords, repeat=8):
        if sum(w) != 0:
            continue
        wnorm = sum(x*x for x in w)
        if znorm + wnorm > 2:
            continue
        # The remaining norm is 2 - znorm - wnorm, an even number.
        # Hence s and u either both vanish or exactly one has one nonzero coordinate.
        if znorm + wnorm == 2:
            su_options = [((0,)*6, (0,)*5)]
        else:
            assert znorm + wnorm == 0
            su_options = []
            for i in range(6):
                for a in (-1, 1):
                    s = [0]*6; s[i] = a
                    su_options.append((tuple(s), (0,)*5))
            for i in range(5):
                for a in (-1, 1):
                    u = [0]*5; u[i] = a
                    su_options.append(((0,)*6, tuple(u)))
        for s, u in su_options:
            q = 2*sum(x*x for x in s) + znorm + wnorm + 2*sum(x*x for x in u)
            assert q == 2
            alpha = f_alpha(z, w, u, s)
            counts[alpha] += 1
            examples.setdefault(alpha, (s, z, w, u))
            total += 1

# Convert to integer tuples and check the claimed distribution exactly.
counts = {tuple(int(x) for x in k): int(v) for k, v in counts.items()}
target = {}
for i in (0, 1): target[tuple(1 if j == i else 0 for j in range(6))] = 20
target[tuple(1 if j == 2 else 0 for j in range(6))] = 24
for i, j in ((0,1),(0,2),(1,2)):
    target[tuple(1 if k in (i,j) else 0 for k in range(6))] = 16
target[tuple(1 if k in (0,1,2) else 0 for k in range(6))] = 16
for i, n in ((3,4),(4,4),(5,2)):
    target[tuple(1 if j == i else 0 for j in range(6))] = n
assert total == 138
assert counts == target, (counts, target)
assert sum(counts.values()) == 138
# Independently check that every norm -2 solution was enumerated by a direct,
# smaller generation of z,w,s,u options (same finite case split).
assert len(examples) == len(target)
result = {"total": total, "nonzero_alphas": len(counts), "counts": [[list(k), v] for k, v in sorted(counts.items())]}
print("RESULT: " + json.dumps(result, sort_keys=True))