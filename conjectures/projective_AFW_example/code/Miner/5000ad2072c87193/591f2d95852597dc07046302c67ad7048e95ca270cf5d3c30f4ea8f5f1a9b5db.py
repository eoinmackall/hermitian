import json, itertools

# ---- Part 1: the core congruence arithmetic (pure modular check) ----
# Claim: there are no integers A = int(v u), C = int(c u) with
#   A = 2 (mod 4),  C = 0 (mod 2),  A - 2C = 0 (mod 32).
bad = []
for A in range(32):
    for C in range(32):
        if A % 4 == 2 and C % 2 == 0 and (A - 2*C) % 32 == 0:
            bad.append((A, C))
assert bad == [], bad

# ---- Part 2: a concrete lattice model showing the hypotheses are consistent ----
# Lambda = the G-invariant lattice of the paper's example (Gram matrix below),
# N = NS(Y)^G modelled as Z*e_2.
G = [[4,6,0,0],[6,4,6,4],[0,6,4,0],[0,4,0,0]]
def dot(a,b):
    return sum(a[i]*G[i][j]*b[j] for i in range(4) for j in range(4))
E = [[1 if i==j else 0 for j in range(4)] for i in range(4)]
e2 = E[1]

# membership in 2*Lambda + Z*e2 :  reduce mod 2 and test membership in span of e2 mod 2
def in_2L_plus_N(v):
    # solve v = 2*w + k*e2 over Z  <=>  v mod 2 in span{e2 mod 2} over Z/2
    for k in (0,1):
        w = [ (v[i] - k*(e2[i])) for i in range(4) ]
        if all(x % 2 == 0 for x in w):
            return True
    return False

# sanity: dot is symmetric, even, non-degenerate
for a,b in itertools.product([E[i] for i in range(4)], repeat=2):
    assert dot(a,b) == dot(b,a)
    assert dot(a,a) % 2 == 0
assert all(dot(a,b)==0 for b in [E[i] for i in range(4)]) == False

found = []
R = range(-8,9)
for u in itertools.product(R, repeat=4):
    if not all(dot(u, E[j]) % 2 == 0 for j in range(4)):      # x.u even for every invariant x
        continue
    if dot(u, e2) % 32 != 0:                                   # gamma.u = 0 mod 32 for gamma in NS^G
        continue
    if all(dot(u, E[j]) == 0 for j in range(4)):               # exclude u = 0 in the lattice
        continue
    for v in itertools.product(R, repeat=4):
        if dot(v,u) % 4 == 2 and not in_2L_plus_N(v):
            found.append((list(u), list(v)))
            break
    if found:
        break

assert found, "no lattice instance found"
u, v = found[0]
# verify all hypotheses on the instance, and the lattice shadow of the conclusion
assert all(dot(u, E[j]) % 2 == 0 for j in range(4))
assert dot(u, e2) % 32 == 0
assert dot(v,u) % 4 == 2
assert not in_2L_plus_N(v)
# and check the general implication inside this lattice: for the found u, no c in Lambda has v-2c in N
# (N = Z*e2 is primitive: alpha in N iff dot(alpha, x) = 0 for all x in N^perp is avoided; here we
#  test membership of v-2c in N directly: alpha = k*e2 for some k)
def in_N(a):
    return all(a[i] == (a[1]*e2[i]) for i in range(4))
bad_c = [list(c) for c in itertools.product(R, repeat=4) if in_N([v[i]-2*c[i] for i in range(4)])]
assert bad_c == [], bad_c
print("RESULT: " + json.dumps({"core_congruence_inconsistent": (bad==[]), "instance_u": u, "instance_v": v,
                               "v_dot_u": dot(v,u), "e2_dot_u": dot(u,e2),
                               "pairings_of_u_with_basis": [dot(u,E[j]) for j in range(4)]}))
