import json, hashlib
# Coordinates for the 13 basis vectors coming from D_6 and A_7, followed by u_1,...,u_5.
C = Matrix(ZZ, 19, 18)
for i in range(5):
    C[i,i] = 1
    C[5,i] = 1          # a_i = e_i + e_6
C[5,5] = 2              # b = 2e_6
for i in range(7):
    C[6+i,6+i] = 1
    C[13,6+i] = -1      # c_i = e_i - e_8
for k in range(5):
    C[14+k,13+k] = 1    # u_k standard
# The quadratic form is -I on D_6 and A_7 and -2I on the final summand.
Q = diagonal_matrix([ZZ(-1)]*14 + [ZZ(-2)]*5)
B = C.transpose()*Q*C
# Independent explicit formulas for the Gram matrix.
B2 = Matrix(ZZ, 18, 18)
for i in range(5):
    for j in range(5):
        B2[i,j] = -(1 + int(i == j))
for i in range(5):
    B2[i,5] = B2[5,i] = -2
B2[5,5] = -4
for i in range(7):
    for j in range(7):
        B2[6+i,6+j] = -(1 + int(i == j))
for k in range(5):
    B2[13+k,13+k] = -2
assert B == B2

def v(*inds):
    return vector(ZZ, [int(i in inds) for i in range(6)])
cols = [v(0),v(0,2),v(1),v(1,2),v(2),vector(ZZ,6),v(0,1,2),v(1,2),v(0,2),v(2),v(0,1),v(1),v(0),v(0),v(1),v(2),v(3),v(4)]
assert len(cols) == 18
F = Matrix(ZZ, 6, 18)
for j,w in enumerate(cols):
    for i in range(6):
        F[i,j] = w[i]
G = Matrix(ZZ, 24, 24)
for i in range(6):
    G[i,i] = -8
for i in range(6):
    for j in range(18):
        G[i,6+j] = -4*F[i,j]
        G[6+j,i] = -4*F[i,j]
H = B - 2*F.transpose()*F
for i in range(18):
    for j in range(18):
        G[6+i,6+j] = H[i,j]
expected_diag = [1]*10 + [2]*2 + [4]*10 + [8]*2
D = diagonal_matrix(expected_diag)
D0,U,V = G.smith_form()
assert U*G*V == D0
assert D0 == D
assert abs(int(U.det())) == 1
assert abs(int(V.det())) == 1
assert int(G.det()) == 268435456 == 2^28
assert all(D0[i,j] == 0 for i in range(24) for j in range(24) if i != j)
assert all(expected_diag[i] % expected_diag[i-1] == 0 for i in range(1,24))
canon = ';'.join(','.join(str(D0[i,j]) for j in range(24)) for i in range(24))
print('det G =', int(G.det()))
print('det U, det V =', int(U.det()), int(V.det()))
print('D0 hash =', hashlib.sha256(canon.encode()).hexdigest())
result = {'verified_certificate':'U*G*V=D', 'diagonal':[int(x) for x in expected_diag], 'det_G':int(G.det()), 'det_U':int(U.det()), 'det_V':int(V.det()), 'D0_sha256':hashlib.sha256(canon.encode()).hexdigest()}
print('RESULT: ' + json.dumps(result, sort_keys=True))