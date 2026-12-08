from sage.all import *
import json
# Product ring U = QQ x QQ (two connected components). mu_2(U) = {(a,b) in (QQ^*)^2 : (a,b)^2=(1,1)}.
mu2 = []
for a in (1,-1):
    for b in (1,-1):
        if (a*a, b*b) == (1,1):
            mu2.append((int(a),int(b)))
print("mu_2(U) for U = QQ x QQ:", mu2, " count =", len(mu2))
assert mu2 == [(1,1),(1,-1),(-1,1),(-1,-1)]
assert len(mu2) == 4
# The constant group {+/-1} would give 2 on this base. mu_2 (the sheaf) gives 4 = {+/-1} x {+/-1}
# on a disconnected base. Hence the kernel of O_d -> PGO_d must be written as mu_2, not the constant {+/-1}.
result = {"mu2_on_disconnected_ring_count": len(mu2),
          "mu2_on_disconnected_ring_elements": [list(x) for x in sorted(mu2, key=str)]}
print("RESULT: " + json.dumps(result, sort_keys=True))
