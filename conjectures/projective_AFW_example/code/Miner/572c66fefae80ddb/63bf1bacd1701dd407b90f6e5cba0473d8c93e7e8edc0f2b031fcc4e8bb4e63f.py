import sympy as sp
import json
import sympy.matrices.normalforms as nf

G = sp.Matrix([[4,6,0,0],[6,4,6,4],[0,6,4,0],[0,4,0,0]])
e = [sp.Matrix(v) for v in [(1,0,0,0),(0,1,0,0),(0,0,1,0),(0,0,0,1)]]

def dot(x,y):
    return (x.T*G*y)[0]

# A proposed basis of T=N^perp intersect Lambda.
U = sp.Matrix([[2,1,0],[-3,-3,-1],[0,1,0],[0,0,1]])
u = [U[:,j] for j in range(3)]
assert all(dot(x,e[1]) == 0 for x in u)
assert U.rank() == 3

# General x in Lambda satisfying x.e2=0 is aU with integral coefficients.
x1,x2,x3,x4,a,b,c = sp.symbols('x1 x2 x3 x4 a b c', integer=True)
x = sum((v for v in []), sp.zeros(4,1)) if False else sp.Matrix([x1,x2,x3,x4])
constraint = sp.expand(3*x1+2*x2+3*x3+2*x4)
representation = sp.expand((U*sp.Matrix([a,b,c])-x))
# With b=x3, c=x4, a=(x1-x3)/2 and x2=-3(x1+x3)/2-x4,
# the representation is exact; check the resulting symbolic identity.
rep = U*sp.Matrix([(x1-x3)/2,x3,x4])
assert sp.simplify(rep-sp.Matrix([x1,-3*(x1+x3)/2-x4,x3,x4])) == sp.zeros(4,1)
assert sp.expand(x2 + 3*(x1+x3)/2+x4) == sp.expand(constraint/2)

# Images of the Lambda basis under projection along N.
V = sp.Matrix(4,3,lambda i,j: sp.Rational(0))
for j in range(4):
    p = sp.expand(e[j] - dot(e[j],e[1])/4*e[1])
    if j == 0:
        assert p == sp.Matrix([1,-sp.Rational(3,2),0,0])
    elif j == 1:
        assert p == sp.zeros(4,1)
    elif j == 2:
        assert p == sp.Matrix([0,-sp.Rational(3,2),1,0])
    else:
        assert p == sp.Matrix([0,-1,0,1])

M = sp.Matrix([[sp.Rational(1,2),-sp.Rational(1,2),0],[0,1,0],[0,0,1]])
V = sp.Matrix([[1,0,0],[-sp.Rational(3,2),-sp.Rational(3,2),-1],[0,1,0],[0,0,1]])
assert U*M == V
H = U.T*G*U
assert H == sp.Matrix([[-20,-28,-12],[-28,-28,-12],[-12,-12,-4]])
assert H.det() == -256
K = sp.Rational(1,2)*H*M
assert K == sp.Matrix([[-5,-9,-6],[-7,-7,-6],[-3,-3,-2]])
assert all(entry.is_integer for entry in K)
assert K.det() == -16
S = nf.smith_normal_form(K)
assert S == sp.diag(1,4,4)
# K integer and det(K)=-16 give [2T^*:P]=16; SNF independently agrees.
print('RESULT: '+json.dumps({'K_determinant':int(K.det()),'smith_diagonal':[int(S[i,i]) for i in range(3)]},sort_keys=True))