import json
from itertools import product

# Exact matrices for the construction.
A = Matrix(ZZ, [
 [2,-1,0,0,0,0,0,0], [-1,2,-1,0,0,0,0,0],
 [0,-1,2,-1,0,0,0,0], [0,0,-1,2,-1,0,0,0],
 [0,0,0,-1,2,-1,0,-1], [0,0,0,0,-1,2,-1,0],
 [0,0,0,0,0,-1,2,0], [0,0,0,0,-1,0,0,2]])
B = Matrix(ZZ, [
 [1,0,0,0,1,0,0,0], [0,1,0,0,1,0,0,0],
 [0,0,1,0,1,0,0,1], [0,0,0,1,1,0,0,2],
 [0,0,0,0,2,0,0,3], [0,0,0,0,0,1,0,1],
 [0,0,0,0,0,0,1,3], [0,0,0,0,0,0,0,4]])
G = B*A*B.transpose()
assert A.det() == 1
assert A.is_positive_definite()
assert B.det() == 8
assert G.det() == 64
assert G.is_positive_definite()

# A basis of the standard D8 lattice, used to check its Gram determinant.
C = Matrix(ZZ, [
 [1,-1,0,0,0,0,0,0], [0,1,-1,0,0,0,0,0],
 [0,0,1,-1,0,0,0,0], [0,0,0,1,-1,0,0,0],
 [0,0,0,0,1,-1,0,0], [0,0,0,0,0,1,-1,0],
 [0,0,0,0,0,0,1,-1], [0,0,0,0,0,0,1,1]])
H = C*C.transpose()
assert abs(int(C.det())) == 2
assert H.det() == 4
assert H.is_positive_definite()

# Smith decomposition D = U G V and the induced dual quadratic form.
D,U,V = G.smith_form()
assert D == U*G*V
assert abs(int(U.det())) == 1 and abs(int(V.det())) == 1
assert D == diagonal_matrix(ZZ, [1,1,1,1,1,1,8,8])
Q = U.transpose().inverse()*G.inverse()*U.inverse()
assert Q == Q.transpose()
yr = Matrix(ZZ,8,1,[0,0,0,0,0,0,1,3])
ys = Matrix(ZZ,8,1,[0,0,0,0,0,0,2,5])

def mod2Z(x,y):
    d = QQ(x-y)
    return d.denominator() == 1 and int(d.numerator()) % 2 == 0

def qform(matrix, y):
    return QQ((y.transpose()*matrix*y)[0,0])

qyr = qform(Q,yr)
qys = qform(Q,ys)
cross = QQ((yr.transpose()*Q*ys)[0,0])
assert mod2Z(qyr, QQ(-1)/8)
assert mod2Z(qys, QQ(1)/8)
assert cross.denominator() == 1

# The two vectors give all 64 elements of (Z/8)^2, and their quadratic
# form is (-a^2+b^2)/8 modulo 2Z.  Check every element, not just generators.
seen = set()
for a,b in product(range(8), repeat=2):
    z = a*yr+b*ys
    residue = (int(z[6,0]) % 8, int(z[7,0]) % 8)
    seen.add(residue)
    assert mod2Z(qform(Q,z), QQ(-a*a+b*b)/8)
assert len(seen) == 64
# The coordinate transform is unimodular, so this really is a basis.
assert abs(int(Matrix(ZZ,[[1,2],[3,5]]).det())) == 1

# Standard D8 dual representatives and its quadratic module.
def dot(x,y):
    return QQ(sum(x[i]*y[i] for i in range(8)))
def in_D8(x):
    return all(x[i].denominator() == 1 for i in range(8)) and int(sum(x[i] for i in range(8))) % 2 == 0
zero = vector(QQ,[0]*8)
e1 = vector(QQ,[1]+[0]*7)
omega = vector(QQ,[QQ(1)/2]*8)
f1 = omega
f2 = e1+omega
reps = [zero,f1,f2,f1+f2]
# These are four distinct D8 cosets, each of order dividing two.
for i in range(4):
    assert in_D8(reps[i]+reps[i])
    for j in range(i+1,4):
        assert not in_D8(reps[i]-reps[j])
# In the basis f1,f2, q(u f1+v f2)=uv modulo 2Z.
for u,v in product(range(2),repeat=2):
    x = u*f1+v*f2
    assert mod2Z(dot(x,x), u*v)

# Exhaustive check of the final direct-sum identification.  The target
# coordinates (r,s) use the swapped M-generators: (a,b)=(s,r).
for u,v,r,s in product(range(2),range(2),range(8),range(8)):
    xd = u*f1+v*f2
    am,bm = s,r
    xm = am*yr+bm*ys
    actual = -dot(xd,xd) - qform(Q,xm)
    target = QQ(u*v) + QQ(-r*r+s*s)/8
    assert mod2Z(actual,target)

print('checked detA=1, indexB=8, detG=64, detD8=4; SNF and all 64 M classes and all 256 direct-sum coordinates')
print('qyr =', qyr, 'qys =', qys, 'cross =', cross)
print('RESULT: '+json.dumps({'ok':True,'detA':int(A.det()),'abs_detB':abs(int(B.det())),'detG':int(G.det()),'detD8':int(H.det()),'smith_diagonal':[int(D[i,i]) for i in range(8)],'qyr':str(qyr),'qys':str(qys),'cross':str(cross),'m_classes_checked':int(64),'direct_sum_coordinates_checked':int(256)},sort_keys=True))