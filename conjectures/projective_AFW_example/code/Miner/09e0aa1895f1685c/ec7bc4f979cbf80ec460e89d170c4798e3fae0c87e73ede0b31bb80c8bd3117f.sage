import json
K.<z> = CyclotomicField(8)
roots = [z, z^3, z^5, z^7]
assert all(a^4 == -1 for a in roots)
assert len([a for a in roots]) == 4

partitions = [((0,1),(2,3)), ((0,2),(1,3)), ((0,3),(1,2))]
lines = []
for (p,q) in partitions:
    for a in roots:
        for b in roots:
            u = [K(0)]*4
            v = [K(0)]*4
            u[p[0]] = a
            u[p[1]] = K(1)
            v[q[0]] = b
            v[q[1]] = K(1)
            # Check the parametric line lies on Fermat quartic:
            # For every point s*u+t*v, sum coordinates^4 = (a^4+1)s^4+(b^4+1)t^4 = 0.
            assert a^4 + 1 == 0 and b^4 + 1 == 0
            lines.append((u,v))

assert len(lines) == 48

def plucker(u,v):
    cs = []
    for i in range(4):
        for j in range(i+1,4):
            cs.append(u[i]*v[j] - u[j]*v[i])
    first = next(c for c in cs if c != 0)
    cs = [c/first for c in cs]
    return tuple(cs)

pls = [plucker(u,v) for (u,v) in lines]
assert len(set(pls)) == 48, "lines not all distinct"

# Build Gram/intersection matrix.  Diagonal -2; off-diagonal 1 if the
# two projective lines meet, else 0.  Four row vectors span dimension 3
# iff the two distinct 2-dimensional vector subspaces intersect nontrivially.
n = len(lines)
M = matrix(ZZ, n, n, 0)
for i in range(n):
    M[i,i] = -2
meet_count = 0
for i in range(n):
    ui, vi = lines[i]
    for j in range(i+1,n):
        uj, vj = lines[j]
        r = matrix(K, [ui, vi, uj, vj]).rank()
        assert r in (3,4), (i,j,r)
        val = 1 if r == 3 else 0
        M[i,j] = val
        M[j,i] = val
        meet_count += val

rQ = M.rank()
assert rQ == 20, rQ

# Smith nonzero elementary divisors if Sage supports it
D = M.smith_form(transformation=False)
# D is diagonal integer matrix; collect nonzero diagonal entries
diag = [abs(ZZ(D[i,i])) for i in range(D.nrows()) if D[i,i] != 0]
# Smith nonzero positive entries are first rQ positions if method returns diagonal
assert len(diag) == 20, diag
print("meet_count", meet_count)
print("rank", rQ)
print("smith_nonzero", diag)
print("RESULT: " + json.dumps({"distinct_lines": len(set(pls)), "meet_count": int(meet_count), "rank": int(rQ), "smith_nonzero": [int(x) for x in diag]}, sort_keys=True))
