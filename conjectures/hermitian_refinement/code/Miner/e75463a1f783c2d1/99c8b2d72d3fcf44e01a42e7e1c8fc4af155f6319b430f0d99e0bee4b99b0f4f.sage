import json
rows = [
[0,1,2,3,3,0,0,0,0,1,3,3,1,0,1,5],
[3,2,0,1,1,2,3,3,2,1,0,0,2,1,7,7],
[1,3,0,0,1,2,3,1,3,1,1,1,1,1,3,5],
[0,0,3,2,2,3,1,3,2,0,0,2,0,2,4,4],
[0,3,1,3,0,3,3,1,1,2,3,3,1,0,6,4],
[3,0,2,2,1,0,3,1,2,2,3,3,3,2,7,5]
]
m = [4]*14 + [8,8]
w = [8//mi for mi in m]
A = matrix(ZZ, rows)
R = matrix(ZZ, [[w[i]*int(rows[r][i]) for i in range(16)] for r in range(6)])
# q vanishes on each of the six generators.
qnum = [sum(ZZ(w[i])*ZZ(rows[r][i])**2 for i in range(16)) for r in range(6)]
assert all(qi % 16 == 0 for qi in qnum)
# Integer congruence lattice K: R z = 0 (mod 8).
M = R.augment(-8*matrix.identity(ZZ,6))
ker = M.right_kernel_matrix()
assert ker.dimensions() == (16,22)
assert ker*M.transpose() == 0
B = ker.matrix_from_columns(range(16))
assert B.rank() == 16
assert all(x % 8 == 0 for x in list(B*R.transpose()))
# All 16 relations m_i*delta_i and the 6 generator rows lie in K.
Ln = matrix(ZZ, [[m[i] if i == j else 0 for j in range(16)] for i in range(16)])
E = Ln.stack(A)
assert E.nrows() == 22
assert all(x % 8 == 0 for x in list(E*R.transpose()))
# Express the same relation lattice in the row basis B of K.
Crows = []
for v in E.rows():
    c = B.transpose().solve_right(vector(ZZ,v))
    assert all(x in ZZ for x in c)
    assert vector(ZZ,c)*B == vector(ZZ,v)
    Crows.append([ZZ(x) for x in c])
C = matrix(ZZ,Crows)
S,U,V = C.smith_form()
assert U*C*V == S
assert abs(U.det()) == 1 and abs(V.det()) == 1
expected = [1]*10 + [2]*2 + [4]*4
assert S.nrows() == 22 and S.ncols() == 16
assert [ZZ(S[i,i]) for i in range(16)] == expected
assert all(S[i,j] == 0 for i in range(22) for j in range(16) if i != j)
assert all(S[i,j] == 0 for i in range(16,22) for j in range(16))
# Independent order check for D using Z^16/(L_N+Lambda).
SE,UE,VE = E.smith_form()
assert UE*E*VE == SE
assert abs(UE.det()) == 1 and abs(VE.det()) == 1
index_E = prod(SE[i,i] for i in range(16))
abs_A = prod(m)
assert abs_A % index_E == 0
Dorder = abs_A // index_E
assert Dorder == 2**12
assert prod(expected) == 2**10
assert abs_A == Dorder**2 * prod(expected)
result = {
    'D_order': int(Dorder),
    'discriminant_group_order_exponent': int(34),
    'quotient_order': int(prod(expected)),
    'smith_diagonal': [int(x) for x in expected],
    'q_numerators_mod_16': [int(qi % 16) for qi in qnum]
}
print('RESULT: ' + json.dumps(result, sort_keys=True))