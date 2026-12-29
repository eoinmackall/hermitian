import json
from collections import defaultdict

# Exact linear combinations in NS(S), with one formal variable xQ for [Q]-[O].
def add(*terms):
    out = defaultdict(int)
    for scale, poly in terms:
        for key, coeff in poly.items():
            out[key] += scale * coeff
    return {k:v for k,v in out.items() if v}

def scale(a, poly):
    return {k:a*v for k,v in poly.items() if a*v}

f = 'f'; xQ = 'xQ'
def C(j,k): return f'C{j},{k}'

# e722d8: [2Q]-[O] = 2([Q]-[O]) - 2f + D.
D = {}
for key, coeff in [(C(2,1),1),(C(3,1),1),(C(4,1),1),(C(4,2),2),(C(4,3),1),(C(5,3),1),(C(6,1),1)]:
    D[key] = coeff
X = add((1,{xQ:2}),(1,{f:-2}),(1,D))

# 4dc813: r_{2Q,P} = -2f + B.
B = {}
for key, coeff in [(C(3,1),1),(C(3,2),1),(C(5,1),1),(C(5,2),1),(C(6,1),1),(C(6,2),2),(C(6,3),1)]:
    B[key] = coeff
r2QP = add((1,{f:-2}),(1,B))

# The cocycle identity gives the target as -2*x_{2Q} - r_{2Q,P}.
t_before_substitution = add((-2,X),(-1,r2QP))
assert t_before_substitution[xQ] == -4
assert t_before_substitution[f] == 6

# a5a431: 4*xQ = 8f - E_2-E_3-E_4-E_5-E_6,
# where E_j are the indicated weighted component sums.
E = {}
groups = {
    2: [(1,3),(2,2),(3,1)],
    3: [(1,3),(2,2),(3,1)],
    4: [(1,2),(2,4),(3,2)],
    5: [(1,1),(2,2),(3,3)],
    6: [(1,3),(2,2),(3,1)],
}
for j, entries in groups.items():
    for k, coeff in entries:
        E[C(j,k)] = coeff
four_xQ = add((1,{f:8}),(-1,E))
assert four_xQ[xQ] if xQ in four_xQ else True

# Substitute 4*xQ = four_xQ into t = -4*xQ + (terms independent of xQ).
t = add((1,{k:v for k,v in t_before_substitution.items() if k != xQ}),(-1,four_xQ))
expected = {
    f:-2,
    C(2,1):1, C(2,2):2, C(2,3):1,
    C(3,2):1, C(3,3):1,
    C(5,2):1, C(5,3):1,
}
assert t == expected, (t, expected)
mod2 = sorted(k for k,v in t.items() if v % 2)
claimed = sorted([C(2,1),C(2,3),C(3,2),C(3,3),C(5,2),C(5,3)])
assert mod2 == claimed
print('RESULT: ' + json.dumps({'exact_components': {k:t[k] for k in sorted(t)}, 'class_mod_2': mod2}, sort_keys=True))