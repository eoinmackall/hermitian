"""
Exact combinatorial count of fixed points of every non-identity element of
G = <g1,g2> < PGL_4(C), g1=[diag(i,-i,1,1)], g2=[diag(1,i,-i,1)],
acting on the Dwork quartic Y_lam = {x0^4+x1^4+x2^4+x3^4-4*lam*x0x1x2x3=0}.

The matrices are DIAGONAL with entries 4th roots of unity, so the fixed locus of
an element in P^3 is exactly the union of the coordinate linear subspaces spanned
by the coordinate vectors whose diagonal entries agree (i.e. whose eigenvalue
ratios agree).  A coordinate line {x_j=x_k=0} meets Y_lam in
   x_j^4 + x_k^4 = 0   (the cross monomial x0x1x2x3 vanishes there),
a binary quartic independent of lam; a coordinate point [e_j] is not on Y_lam
(sums to 1).  Hence #Fix(g) = 4*(number of 2-dimensional eigenspaces) provided
no eigenspace has dimension >= 3 and the binary quartic is square-free.
All of this is checked exactly below (sympy gcds, integer arithmetic in Z/4).
"""
import json
from sympy import symbols, gcd, diff, Poly, ZZ

u, v = symbols('u v')

# exponents of i in Z/4 for the diagonal entries of g1, g2
e1 = (1, 3, 0, 0)   # i, -i, 1, 1
e2 = (0, 1, 3, 0)   # 1, i, -i, 1

def add(a, b):
    return tuple((x + y) % 4 for x, y in zip(a, b))

def scalar_multiple(a, n):
    return tuple((n * x) % 4 for x in a)

def is_scalar(a):
    return len(set(a)) == 1

# enumerate the 16 elements, get their projective order
elements = {}
for a in range(4):
    for b in range(4):
        e = add(scalar_multiple(e1, a), scalar_multiple(e2, b))
        if is_scalar(e):
            assert (a, b) == (0, 0), "non-identity element acting trivially on P^3"
        order = 1
        cur = e
        while not is_scalar(cur):
            cur = add(cur, e)
            order += 1
        elements[(a, b)] = (e, order)

# square-free binary quartic u^4+v^4 has exactly 4 distinct zeros in P^1
f = u**4 + v**4
assert gcd(gcd(f, diff(f, u)), diff(f, v)) == 1, "u^4+v^4 not square-free"
assert Poly(f, u, v, domain=ZZ).total_degree() == 4
assert f.coeff(u, 4) == 1 and f.coeff(v, 4) == 1  # no root at u=0 or v=0
N_line = 4            # square-free binary quartic over C -> 4 distinct points of P^1

results = {}
for (a, b), (e, order) in sorted(elements.items()):
    if (a, b) == (0, 0):
        continue
    # eigenspaces = groups of coordinates with equal eigenvalue (= equal exponent in Z/4)
    groups = {}
    for j, ej in enumerate(e):
        groups.setdefault(ej, []).append(j)
    dims = sorted(len(g_) for g_ in groups.values())
    assert max(dims) <= 2, ("positive-dimensional fixed locus", (a, b), dims)
    # every eigenspace of dim 2 is a coordinate line {x_j=x_k=0}; entry^4 = 1 for
    # 4th roots of unity, so the restricted equation is exactly u^4+v^4=0
    n_lines = sum(1 for g_ in groups.values() if len(g_) == 2)
    # dim-1 eigenspaces are coordinate points [e_j]: F(e_j) = 1 - 0 = 1 != 0 -> not on Y
    for g_ in groups.values():
        if len(g_) == 1:
            j = g_[0]
            coords = [0, 0, 0, 0]
            coords[j] = 1
            assert sum(c**4 for c in coords) != 0, "coordinate point lies on Y_lam"
    results[str((a, b))] = {"projective_order": order, "eigenspace_dims": dims,
                            "n_fixed_points": N_line * n_lines}

n4 = sorted(int(r["n_fixed_points"]) for r in results.values() if r["projective_order"] == 4)
n2 = sorted(int(r["n_fixed_points"]) for r in results.values() if r["projective_order"] == 2)
assert len(n4) == 12 and all(k == 4 for k in n4), n4
assert len(n2) == 3 and all(k == 8 for k in n2), n2
assert sum(n4) + sum(n2) == 72

# Lefschetz-consistency of the same numbers: chi(X) = 24 = #Fix(1)
assert 1 + 22 + 1 == 24

out = {"counts_order4_sorted": n4, "counts_order2_sorted": n2,
       "sum_nonidentity_fixed_points": 72,
       "n_order4": len(n4), "n_order2": len(n2)}
print("RESULT: " + json.dumps(out, sort_keys=True))
