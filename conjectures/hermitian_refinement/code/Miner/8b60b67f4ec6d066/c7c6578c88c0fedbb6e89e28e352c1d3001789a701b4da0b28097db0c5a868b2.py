import itertools
import json

def pair_type_counts(v):
    oo = mm = ee = 0
    for j in range(4):
        p = (v[2*j], v[2*j+1])
        if p == (1, 1):
            oo += 1
        elif p == (0, 0):
            ee += 1
        else:
            mm += 1
    return oo, mm, ee

def allowed(v):
    oo, mm, ee = pair_type_counts(v)
    return (oo, mm, ee) in {(2, 2, 0), (3, 0, 1)}

patterns = [v for v in itertools.product((0, 1), repeat=8) if allowed(v)]
assert len(patterns) == 28
checked = 0
for alpha in patterns:
    for delta in patterns:
        gamma = tuple(alpha[i] ^ delta[i] for i in range(8))
        u = sum(1 for i in range(8) if gamma[i] == 1 and alpha[i] == 0)
        v = sum(1 for i in range(8) if gamma[i] == 1 and alpha[i] == 1)
        assert u == v, (alpha, delta, gamma, u, v)
        checked += 1
assert checked == 784
print("RESULT: " + json.dumps({"patterns": len(patterns), "checked_pairs": checked, "all_u_equals_v": True}, sort_keys=True))