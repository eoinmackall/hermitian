import json
from itertools import product

R = range(4)
Vecs = list(product(R, repeat=2))
Mats = list(product(R, repeat=4))  # (a,b,c,d) = [[a,b],[c,d]]

def scalar(s):
    return (s, 0, 0, s)

def add_scalar(m, s):
    a,b,c,d = m
    return ((a+s)%4, b, c, (d+s)%4)

def canon(m):
    return min(add_scalar(m, s) for s in R)

def twice(m):
    return tuple((2*x)%4 for x in m)

def kernel_size(m):
    a,b,c,d = m
    n = 0
    for x,y in Vecs:
        u = (a*x+b*y)%4
        v = (c*x+d*y)%4
        if u == 0 and v == 0:
            n += 1
    return n

classes = {canon(m): m for m in Mats}
assert len(Mats) == 256
assert len(classes) == 64
zero = canon((0,0,0,0))
Q2 = sorted(k for k,m in classes.items() if canon(twice(m)) == zero)
assert len(Q2) == 8

# A in GL_2(F_2), with A^2+A+I=0 over F_2.
A = ((0,1),(1,1))  # rows, over F_2

def matmul_F2(X,Y):
    return tuple(tuple(sum(X[i][k]*Y[k][j] for k in range(2))%2 for j in range(2)) for i in range(2))

def matadd_F2(X,Y):
    return tuple(tuple((X[i][j]+Y[i][j])%2 for j in range(2)) for i in range(2))
I2 = ((1,0),(0,1))
A2 = matmul_F2(A,A)
assert A2 == matadd_F2(I2, A)  # equivalently A^2+A+I=0 since char 2
assert matadd_F2(matadd_F2(A2,A),I2) == ((0,0),(0,0))
detA = (A[0][0]*A[1][1]-A[0][1]*A[1][0])%2
assert detA == 1
# Lift entries to {0,1} and multiply by 2 in M_2(Z/4Z).
B = tuple(2*A[i][j] for i in range(2) for j in range(2))
assert B == (0,2,2,2)
exceptional = canon(B)
assert exceptional in Q2

rows = []
for k in Q2:
    reps = [m for m in Mats if canon(m) == k]
    assert len(reps) == 4
    ks = sorted(set(kernel_size(m) for m in reps))
    has8 = any(kernel_size(m) == 8 for m in reps)
    rows.append({'class': k, 'representative_kernel_sizes': ks, 'has_kernel_8': has8})

nonzero_nonexceptional = [r for r in rows if r['class'] != zero and r['class'] != exceptional]
exceptional_row = next(r for r in rows if r['class'] == exceptional)
assert len(nonzero_nonexceptional) == 6
assert all(r['has_kernel_8'] for r in nonzero_nonexceptional)
assert not exceptional_row['has_kernel_8']
# Confirm that 2A is a representative of the exceptional class (not merely its canonical key).
assert canon(B) == exceptional

result = {
    'number_of_matrix_classes': len(classes),
    'number_of_2_torsion_classes': len(Q2),
    'exceptional_class_canonical_representative': exceptional,
    '2A': B,
    'rows': rows,
}
print('RESULT: ' + json.dumps(result, sort_keys=True))