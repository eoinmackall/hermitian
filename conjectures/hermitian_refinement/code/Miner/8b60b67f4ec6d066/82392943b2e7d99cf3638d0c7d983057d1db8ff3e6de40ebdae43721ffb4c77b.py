import sympy as sp
import json
A = sp.Matrix([[4,6,0,0],[6,4,6,4],[0,6,4,0],[0,4,0,0]])
g = sp.Matrix([-5,2,-1,1])
f = sp.Matrix([4,-2,2,-3])
t1 = sp.Matrix([3,-1,1,-1])
t2 = sp.Matrix([-2,1,0,1])
NG, TF = sp.Matrix.hstack(g,f), sp.Matrix.hstack(t1,t2)
B = sp.Matrix.hstack(NG,TF)
GN = NG.T*A*NG
GT = TF.T*A*TF
# The orthogonality equations are exactly the two displayed linear equations.
p,q,r,s = sp.symbols('p q r s')
x = sp.Matrix([p,q,r,s])
eq1 = sp.expand((x.T*A*g)[0])
eq2 = sp.expand((x.T*A*f)[0])
assert eq1 == -8*(p+3*q-r-s)
assert eq2 == 4*(p+4*q-r-2*s)
assert sp.solve([eq1,eq2],[r,s],dict=True) == [{r:p+2*q,s:q}]
# The integer parametrization x=p(1,0,1,0)+q(0,1,2,1) is also (p+2q)t1+(p+3q)t2.
for P,Q in [(1,0),(0,1),(2,-1)]:
    assert (P+2*Q)*t1+(P+3*Q)*t2 == sp.Matrix([P,Q,P+2*Q,Q])
assert GN == sp.Matrix([[-8,8],[8,0]])
assert GT == sp.Matrix([[4,0],[0,4]])
assert B.T*A*B == sp.diag(GN,GT)
assert B.det() == 2
assert A.det() == -256
assert sp.diag(GN,GT).det() == -1024
result = {
    'Ag': [int(z) for z in A*g], 'Af': [int(z) for z in A*f],
    'Gram_N': [[int(z) for z in row] for row in GN.tolist()],
    'Gram_T': [[int(z) for z in row] for row in GT.tolist()],
    'det_A': int(A.det()), 'det_B': int(B.det()),
    'det_direct_sum_Gram': int(sp.diag(GN,GT).det()),
}
print('RESULT: ' + json.dumps(result, sort_keys=True))