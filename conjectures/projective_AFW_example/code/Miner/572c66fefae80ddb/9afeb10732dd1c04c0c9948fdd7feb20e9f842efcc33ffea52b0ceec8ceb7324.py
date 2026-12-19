import sympy as sp, json
G = sp.Matrix([[4,6,0,0],[6,4,6,4],[0,6,4,0],[0,4,0,0]])
e2 = sp.Matrix([0,1,0,0])
a = sp.Matrix([1,0,-1,0])       # e1-e3
b = sp.Matrix([0,1,0,-1])       # e2-e4
c = sp.Matrix([2,-3,0,0])       # 2e1-3e2
t3 = sp.Matrix([1,-3,1,0])
B = sp.Matrix.hstack(a,b,c)
assert B.T*G*e2 == sp.zeros(3,1)
assert c-a == t3
H = B.T*G*B
assert H == sp.Matrix([[8,0,8],[0,-4,12],[8,12,-20]])
# Coordinate formulas for an arbitrary T-vector, using 3(x1+x3)+2(x2+x4)=0.
x1,x2,x3,x4 = sp.symbols('x1 x2 x3 x4')
x = sp.Matrix([x1,x2,x3,x4])
k = (x1+x3)/2
expansion = sp.simplify(-x3*a - x4*b + k*c)
assert expansion == sp.simplify(x - (3*x1+2*x2+3*x3+2*x4)/2 * sp.Matrix([0,1,0,0]))
# Under the T-condition this is exactly x, and k is integral since x1+x3 is even.
assert sp.simplify(expansion - x) == sp.simplify((3*x1+2*x2+3*x3+2*x4)/2 * sp.Matrix([0,-1,0,0]))
# Orthogonal projections of the standard basis along Qe2.
projections = []
for i in range(4):
    ei = sp.eye(4)[:,i]
    p = sp.simplify(ei - (ei.T*G*e2)[0]/4 * e2)
    projections.append(p)
assert projections[0] == c/2
assert projections[1] == sp.zeros(4,1)
assert projections[2] == c/2-a
assert projections[3] == -b
# t3/4 lies in T^*: its pairings with a,b,c are 0,3,-7.
z = t3/4
pairings = sp.simplify(B.T*G*z)
assert pairings == sp.Matrix([0,3,-7])
assert all(v.is_integer for v in pairings)
assert 2*z == t3/2
# In the basis a,b,c, t3/2 has coordinates (-1/2,0,1/2), whereas P has coordinates (m,n,k/2).
coords_t3half = sp.Matrix([-sp.Rational(1,2),0,sp.Rational(1,2)])
assert B*coords_t3half == t3/2
# If it lay in P, its a-coordinate would be an integer m=-1/2, impossible.
assert coords_t3half[0] == -sp.Rational(1,2) and not coords_t3half[0].is_integer
result = {'H': [[int(v) for v in row] for row in H.tolist()],
          'projection_coordinates': ['c/2','0','c/2-a','-b'],
          'dual_pairings': [int(v) for v in pairings],
          't3_half_coordinates': [str(v) for v in coords_t3half]}
print('RESULT: ' + json.dumps(result, sort_keys=True))