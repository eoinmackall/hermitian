import json

n = 16
I = identity_matrix(ZZ, n)
X = matrix(ZZ, n, n)
Y = matrix(ZZ, n, n)

def put_block(M, start, B):
    for i in range(B.nrows()):
        for j in range(B.ncols()):
            M[start+i, start+j] = B[i,j]

I2 = identity_matrix(ZZ, 2)
I4 = identity_matrix(ZZ, 4)
J = matrix(ZZ, [[0,-1],[1,0]])
JJ = block_diagonal_matrix([J,J])
put_block(X, 0, -I2)
put_block(X, 2, -I4)
put_block(X, 6, JJ)
put_block(X, 10, JJ)
put_block(X, 14, I2)
put_block(Y, 0, -I2)
put_block(Y, 2, I4)
put_block(Y, 6, I4)
put_block(Y, 10, -I4)
put_block(Y, 14, -I2)

# These identities show that the eight formal products below exhaust G.
assert X*Y == Y*X
assert X**4 == I
assert Y**2 == I
G_formal = [X**i * Y**j for i in range(4) for j in range(2)]
assert len(G_formal) == 8

# Lift A to Z^16.  Include the relations defining A, and then all
# columns of (g-1) on the standard basis for every formal g.
columns = []
for i in range(14):
    v = vector(ZZ, 16)
    v[i] = 4
    columns.append(v)
for i in range(14, 16):
    v = vector(ZZ, 16)
    v[i] = 8
    columns.append(v)
for g in G_formal:
    D = g - I
    for j in range(16):
        columns.append(vector(ZZ, [D[i,j] for i in range(16)]))
assert len(columns) == 144
R = matrix(ZZ, 16, 144, lambda i,j: columns[j][i])
assert R.rank() == 16

# Exact Smith normal form computation, including verification of its
# unimodular transformation identity.
S_nf, U, V = R.smith_form()
assert U*R*V == S_nf
snf_diagonal = [abs(int(S_nf[i,i])) for i in range(16)]
assert snf_diagonal == [1,1,1,1] + [2]*12
assert all(S_nf[i,j] == 0 for i in range(16) for j in range(144) if i != j)
assert all(snf_diagonal[i+1] % snf_diagonal[i] == 0 for i in range(15))

result = {
    "snf_diagonal": snf_diagonal,
    "relation_columns": int(len(columns)),
    "rank": int(R.rank())
}
print("RESULT: " + json.dumps(result, sort_keys=True))