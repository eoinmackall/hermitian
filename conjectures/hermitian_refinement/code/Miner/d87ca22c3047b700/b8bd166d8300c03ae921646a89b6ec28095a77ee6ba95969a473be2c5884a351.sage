def block_diag(blocks):
    n = sum(b.nrows() for b in blocks)
    M = matrix(ZZ, n)
    offset = 0
    for b in blocks:
        for i in range(b.nrows()):
            for j in range(b.ncols()):
                M[offset+i, offset+j] = b[i,j]
        offset += b.nrows()
    return M

I2 = identity_matrix(ZZ, 2)
I4 = identity_matrix(ZZ, 4)
J = matrix(ZZ, [[0,-1],[1,0]])
J2 = block_diag([J,J])
x = block_diag([I2,J2,-I4,J2,-I2])
y = block_diag([-I2,I4,I4,-I4,-I2])
N = -4*identity_matrix(ZZ,16)
I16 = identity_matrix(ZZ,16)

assert x*y == y*x
assert x^4 == I16 and x^2 != I16
assert y^2 == I16 and y != I16
assert (x*y)^4 == I16 and (x*y)^2 == x^2 != I16
assert (x^2)^2 == I16 and x^2 != I16

cases = [
    ("K1", [x], [0,1]),
    ("K2", [x^2,y], [6,7,8,9]),
    ("K3", [x*y], [14,15]),
]
summary = []
for name, gens, coords in cases:
    rows = []
    for g in gens:
        M = g.change_ring(QQ) - identity_matrix(QQ,16)
        rows += [list(r) for r in M.rows()]
    stacked = matrix(QQ, rows)
    kernel_basis = stacked.right_kernel_matrix()
    assert kernel_basis.nrows() == len(coords), (name, kernel_basis)
    B = matrix(ZZ, [[int(i == j) for j in range(16)] for i in coords])
    for i in coords:
        v = vector(QQ, [int(j == i) for j in range(16)])
        for g in gens:
            assert g.change_ring(QQ)*v == v, (name, i, g)
    # The expected coordinate basis is independent, fixed, and spans the whole fixed space.
    assert B.change_ring(QQ).rank() == kernel_basis.rank()
    gram = B*N*B.transpose()
    assert gram == -4*identity_matrix(ZZ,len(coords)), (name,gram)
    summary.append({"subgroup":name,"rank":len(coords),"gram":str(gram)})

print("x blocks and y blocks commute; all subgroup orders are 4, hence index 2 in an order-8 group.")
print("RESULT: " + __import__('json').dumps({"cases":summary}, sort_keys=True))