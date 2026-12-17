import json
from sage.all import *

K.<zeta> = CyclotomicField(4)      # zeta = i, zeta^2 = -1
assert zeta^2 == -1
Ie = K(1); mIe = K(-1); ze = zeta; mze = -zeta

g1 = diagonal_matrix([ze, -ze, Ie, Ie])
g2 = diagonal_matrix([Ie, ze, -ze, Ie])
mI = -identity_matrix(4)
assert mI == diagonal_matrix([-1,-1,-1,-1])

elems = [(a,b,c) for a in range(4) for b in range(4) for c in range(2)]
def M(u):
    a,b,c = u
    return g1^a * g2^b * mI^c
Ms = {u: M(u) for u in elems}
S = list(set([str(x) for x in Ms.values()]))
assert len(S) == 32, len(S)                      # injective on (Z/4)^2 x Z/2

def add(u,v):
    return ((u[0]+v[0])%4, (u[1]+v[1])%4, (u[2]+v[2])%2)

zero = (0,0,0)
assert Ms[zero] == identity_matrix(4)
# multiplicativity of the parametrisation: proves abelian, closed, and group iso
for u in elems:
    for v in elems:
        assert Ms[u]*Ms[v] == Ms[add(u,v)]
# the three named generators are in the image, so the image is exactly Gamma
assert Ms[(1,0,0)] == g1 and Ms[(0,1,0)] == g2 and Ms[(0,0,1)] == mI
assert Ms[(0,0,1)] != identity_matrix(4)
assert Ms[add((0,0,1),(0,0,1))] == identity_matrix(4)     # -I has order 2
# <g1,g2> = c=0 slice has order 16 and does not contain -I
sub16 = [Ms[(a,b,0)] for a in range(4) for b in range(4)]
assert len(set([str(x) for x in sub16])) == 16
assert str(mI) not in [str(x) for x in sub16]
# g1, g2 have order 4
assert g1^2 == diagonal_matrix([-1,-1,1,1]) and g1^4 == identity_matrix(4) and g1 != identity_matrix(4)
assert g2^2 == diagonal_matrix([1,-1,-1,1]) and g2^4 == identity_matrix(4) and g2 != identity_matrix(4)

# every element is diagonal (so coordinate projections are characters)
for u in elems:
    A = Ms[u]
    for r in range(4):
        for c in range(4):
            if r != c: assert A[r,c] == 0

mu4 = [K(1), ze, K(-1), -ze]
assert sorted([str(t^4) for t in mu4]) == ['1']*4

# enumerate all candidate homomorphisms Gamma -> C^x by values on the generators
def val(f, u): return f[u]
chars = {}
for x in mu4:
    for y in mu4:
        for z in mu4:                      # only z with z^2=1 can occur, but test all
            f = {u: x^u[0] * y^u[1] * z^u[2] for u in elems}
            ok = True
            for u in elems:
                for v in elems:
                    if f[add(u,v)] != f[u]*f[v]:
                        ok = False; break
                if not ok: break
            if ok and f[(0,0,0)] == 1:
                chars[tuple(sorted([(str(u),str(f[u])) for u in elems]))] = f
allchars = list(chars.values())
n_tot = len(allchars)
n_minus = len([f for f in allchars if f[(0,0,1)] == -1])
assert n_tot == 32, n_tot
assert n_minus == 16, n_minus
# distinctness of the 16
assert len(set([tuple(sorted([(str(u),str(f[u])) for u in elems])) for f in allchars if f[(0,0,1)] == -1])) == n_minus

# the four coordinate characters
coord = []
for j in range(4):
    f = {u: Ms[u][j,j] for u in elems}
    for u in elems:
        for v in elems:
            assert f[add(u,v)] == f[u]*f[v]
    assert f[(0,0,0)] == 1
    assert f[(0,0,1)] == -1                       # nontrivial on <-I>
    coord.append(f)
assert len(set([tuple([str(f[u]) for u in elems]) for f in coord])) == 4   # pairwise distinct
for f in coord:
    assert tuple(sorted([(str(u),str(f[u])) for u in elems])) in chars     # each is one of the counted characters

# the inclusion is their direct sum
for u in elems:
    assert Ms[u] == diagonal_matrix([f[u] for f in coord])
# record the values of the four coordinate characters on g1, g2, -I
tbl = [[[str(f[u]) for u in [(1,0,0),(0,1,0),(0,0,1)]] for f in coord]]

# character values on generators for all 16 with chi(-I) = -1
sig = sorted([tuple([str(f[(1,0,0)]), str(f[(0,1,0)]), str(f[(0,0,1)])]) for f in allchars if f[(0,0,1)] == -1])
result = {"order_Gamma": int(32), "abelian_and_iso": True, "n_chars_total": int(n_tot),
          "n_chars_sent_to_minus1": int(n_minus), "n_coord_chars": int(4),
          "coord_on_generators": tbl[0],
          "sixteen_sigs": [list(s) for s in sig]}
print("RESULT: " + json.dumps(result, sort_keys=True))
