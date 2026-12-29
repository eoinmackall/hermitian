import json

# Exact finite computation of the Gram matrix of N_f in an explicit basis.
def e(n, i):
    return [1 if j == i else 0 for j in range(n)]
def dot(a, b):
    return sum(x*y for x, y in zip(a, b))

# Basis d_1,...,d_6 of D_6.
D = []
for i in range(5):
    v = e(6, i)
    v[i+1] -= 1
    D.append(v)
D.append([0, 0, 0, 0, 1, 1])
# Basis a_1,...,a_7 of A_7.
A = []
for i in range(7):
    v = e(8, i)
    v[7] -= 1
    A.append(v)
# Basis of the last summand -2I_5.
U = [e(5, i) for i in range(5)]

# This coordinate basis really generates D_6: its coordinate matrix has
# determinant 2 and its image lies in the index-2 sublattice D_6.
B = Matrix(ZZ, D).transpose()
assert abs(B.det()) == 2
assert all(sum(v) % 2 == 0 for v in D)
GD = Matrix(ZZ, [[-dot(v, w) for w in D] for v in D])
GA = Matrix(ZZ, [[-dot(v, w) for w in A] for v in A])
assert GD.det() == 4 and GA.det() == -8

# f on each basis vector of T, represented by a 0-1 vector in Z^6.
def f_rep(z, w, u):
    F1 = z[0]+z[1]+w[1]+w[3]+w[5]+w[7]+u[0]
    F2 = z[2]+z[3]+w[2]+w[3]+w[6]+w[7]+u[1]
    F3 = z[1]+z[3]+z[4]+w[4]+w[5]+w[6]+w[7]+u[2]
    return [F1 % 2, F2 % 2, F3 % 2, u[3] % 2, u[4] % 2, 0]

tb = [('D', v) for v in D] + [('A', v) for v in A] + [('U', v) for v in U]
r = []
for typ, v in tb:
    if typ == 'D':
        z, w, u = v, [0]*8, [0]*5
    elif typ == 'A':
        z, w, u = [0]*6, v, [0]*5
    else:
        z, w, u = [0]*6, [0]*8, v
    r.append(f_rep(z, w, u))
expected_r = [
    [0,0,1,0,0,0], [1,1,1,0,0,0], [0,0,1,0,0,0],
    [0,1,0,0,0,0], [0,0,1,0,0,0], [0,0,1,0,0,0],
    [1,1,1,0,0,0], [0,1,1,0,0,0], [1,0,1,0,0,0],
    [0,0,1,0,0,0], [1,1,0,0,0,0], [0,1,0,0,0,0],
    [1,0,0,0,0,0], [1,0,0,0,0,0], [0,1,0,0,0,0],
    [0,0,1,0,0,0], [0,0,0,1,0,0], [0,0,0,0,1,0]
]
assert r == expected_r

# Basis of N_f: x_i=(2e_i,0), i=1..6, and y_j=(r_j,t_j), j=1..18.
# Its Gram matrix directly follows from the three orthogonal summands.
M = Matrix(ZZ, 24, 24)
for i in range(6):
    M[i, i] = -8
    for j in range(18):
        M[i, 6+j] = M[6+j, i] = -4*r[j][i]
for j, (typ, v) in enumerate(tb):
    for k, (typ2, w) in enumerate(tb):
        value = -2*dot(r[j], r[k])
        if typ == typ2 == 'D' or typ == typ2 == 'A':
            value -= dot(v, w)
        elif typ == typ2 == 'U':
            value -= 2*dot(v, w)
        M[6+j, 6+k] = value
assert M == M.transpose()
assert M.rank() == 24
assert M.det() == 2**28

# Smith normal form with a transformation certificate.
Ds, Us, Vs = M.smith_form(transformation=True)
assert Us.determinant() in (1, -1)
assert Vs.determinant() in (1, -1)
assert Us*M*Vs == Ds
diag = [int(Ds[i, i]) for i in range(24)]
assert all(Ds[i, j] == 0 for i in range(24) for j in range(24) if i != j)
assert all(Ds[i, i] > 0 for i in range(24))
assert all(Ds[i, i] % Ds[i-1, i-1] == 0 for i in range(1, 24))
expected_diag = [1]*10 + [2]*2 + [4]*10 + [8]*2
assert diag == expected_diag
# The displayed diagonal therefore gives discriminant group
# (Z/2Z)^2 + (Z/4Z)^10 + (Z/8Z)^2.
result = {'gram_determinant': int(M.det()), 'smith_diagonal': diag,
          'discriminant_group': '(Z/2Z)^2 + (Z/4Z)^10 + (Z/8Z)^2'}
print('RESULT: ' + json.dumps(result, sort_keys=True))