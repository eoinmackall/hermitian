import itertools, json

# Exact finite computation of the domain, the 2-torsion values, and their GF(2) rank.
orders = [2, 2] + [2]*5 + [4]*5 + [4, 8]
# Coordinates: D1,D2,H1,...,H5,X1,...,X5,C,C'.
D1, D2, H0, X0, C, Cp = 0, 1, 2, 7, 12, 13
zero = (0,)*14

def add(a, b):
    return tuple((x+y) % m for x, y, m in zip(a, b, orders))

def elem(index, value):
    a = [0]*14
    a[index] = value
    return tuple(a)

def t(J, I):
    J, I = set(J), set(I)
    a = zero
    for j in J:
        if j <= 5:
            a = add(a, elem(H0+j-1, 1))
    if 6 in J:
        a = add(a, elem(C, 2))
    for k in I:
        a = add(a, elem(H0+k-1, 1))
        a = add(a, elem(X0+k-1, 2))
    if I in ({1,2,3,4}, {1,2,3,5}):
        a = add(a, elem(Cp, 4))
    if 3 in I:
        a = add(a, elem(D1, 1))
    return a

def v(J, I):
    S = (set(J) & set(range(1,6))) ^ set(I)
    q = [0]*6
    for j in S:
        q[j-1] ^= 1
    if 6 in J:
        q[5] ^= 1
    return tuple(q)

P = {(0,0,0,0,0,0), (1,1,1,0,0,1), (0,0,0,1,1,1), (1,1,1,1,1,0)}
pairs = []
for J in itertools.combinations(range(1,7), 4):
    for mask in range(32):
        I = tuple(i+1 for i in range(5) if mask & (1 << i))
        if v(J,I) in P:
            pairs.append((J,I))

# Sort as requested: J lexicographic, then I by cardinality and lexicographic.
pairs.sort(key=lambda p: (p[0], len(p[1]), p[1]))
assert len(pairs) == 30
index = {p:i for i,p in enumerate(pairs)}
assert len(index) == 30

# In B[2], use the F2-basis D1,D2,H1,...,H5,2X1,...,2X5,2C,4C'.
# These 14 elements indeed form a basis: their orders are all 2 and their
# coordinates in the stated direct-sum decomposition are independent.
basis_indices = [D1,D2] + list(range(H0,H0+5)) + [X0+k for k in range(5)] + [C,Cp]
basis_values = [elem(D1,1), elem(D2,1)] + [elem(H0+j,1) for j in range(5)] + [elem(X0+j,2) for j in range(5)] + [elem(C,2), elem(Cp,4)]
# Each basis element uses exactly one distinct coordinate of B, so these
# 14 elements are independent and form a basis of B[2].
for i,b in enumerate(basis_values):
    assert sum(x != 0 for x in b) == 1
    assert b[basis_indices[i]] != 0
# Map each coordinate of an even 2-torsion element to its coefficient on this basis.
def coords2(a):
    q = [0]*14
    # D1,D2,H,X coordinates: an even value is 0 or 1 in the order-2 coordinate.
    for j in list(range(0,7)):
        assert a[j] in (0,1)
        q[j] = a[j]
    # Xk coordinate has order 4; its 2-torsion elements are 0 and 2.
    for j in range(7,12):
        assert a[j] in (0,2)
        q[j] = a[j]//2
    # C coordinate: 2-torsion values 0 and 2.
    assert a[12] in (0,2)
    q[12] = a[12]//2
    # C' coordinate: 2-torsion values 0 and 4.
    assert a[13] in (0,4)
    q[13] = a[13]//4
    return tuple(q)

values = [coords2(t(J,I)) for J,I in pairs]
# All values must be 2-torsion and addition must agree with coordinate XOR.
for J,I in pairs:
    a = t(J,I)
    assert all((2*x) % m == 0 for x,m in zip(a,orders))
for i in range(30):
    for j in range(30):
        p, q = pairs[i], pairs[j]
        assert tuple(x ^ y for x,y in zip(values[i],values[j])) == coords2(add(t(*p),t(*q)))

# Rows are coordinates, columns are the 30 domain basis vectors.
rows = [[(values[col][r] & 1) for col in range(30)] for r in range(14)]
# Exact Gaussian elimination over GF(2), returning rank and pivot columns.
a = [row[:] for row in rows]
rank = 0
pivots = []
for col in range(30):
    pivot = next((r for r in range(rank,14) if a[r][col]), None)
    if pivot is None:
        continue
    a[rank], a[pivot] = a[pivot], a[rank]
    for r in range(14):
        if r != rank and a[r][col]:
            a[r] = [x ^ y for x,y in zip(a[r],a[rank])]
    pivots.append(col)
    rank += 1
assert rank == 7, rank
assert pivots == [0,1,2,4,5,6,12], pivots
# Independently compute a basis of the kernel by null-space elimination to verify dimension.
# RREF rows identify nonpivot columns; each free set to 1 yields one kernel vector.
pivot_set = set(pivots)
free = [c for c in range(30) if c not in pivot_set]
kernel_basis = []
for f in free:
    w = [0]*30
    w[f] = 1
    for r,p in enumerate(pivots):
        w[p] = a[r][f]
    kernel_basis.append(w)
# Verify every vector is in the kernel and there are 23 independent vectors.
for w in kernel_basis:
    for r in range(14):
        assert sum(rows[r][c]*w[c] for c in range(30)) % 2 == 0
# rank of kernel basis matrix
kmat = [x[:] for x in kernel_basis]
kr = 0
for col in range(30):
    pivot = next((r for r in range(kr,len(kmat)) if kmat[r][col]), None)
    if pivot is None:
        continue
    kmat[kr],kmat[pivot] = kmat[pivot],kmat[kr]
    for r in range(len(kmat)):
        if r != kr and kmat[r][col]:
            kmat[r] = [x ^ y for x,y in zip(kmat[r],kmat[kr])]
    kr += 1
assert kr == 23
result = {"domain_size":len(pairs), "matrix_shape":[14,30], "rank":rank,
          "pivot_columns_zero_based":pivots, "kernel_dimension":30-rank,
          "kernel_basis_size":len(kernel_basis), "free_columns_zero_based":free}
print(json.dumps(result, sort_keys=True))
print("RESULT: " + json.dumps(result, sort_keys=True))