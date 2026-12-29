import sympy as sp
import json

# Exact symbolic verification of the discriminant quadratic form.
a = sp.symbols('a1:6')
b = sp.symbols('b1:6')
c, d, eg, f = sp.symbols('c d eg f')
K = [{1,2}, {3,4}, {2,4,5}, set(), set()]
L = [{1,3,5,7}, {1,2,5,6}, {1,2,3,4}, set(), set()]

def vec(n):
    return [sp.Integer(0)] * n

def basis_e(n, i, scale=sp.Integer(1)):
    x = vec(n)
    x[i-1] = sp.Rational(scale)
    return x

def add(*xs):
    return [sum(vals) for vals in zip(*xs)]

def scale(x, r):
    return [r*v for v in x]

def omega(l):
    x = [sp.Rational(-1,8)] * 8
    x[l-1] += 1
    return x

def mk(s=None, z=None, w=None, u=None):
    return (s or vec(6)) + (z or vec(6)) + (w or vec(8)) + (u or vec(5))

# Coordinates are (s in Z^6; z in Z^6; w in Z^8; u in Z^5).
# The ambient bilinear form is -2 ds^2 - dz^2 - dw^2 - 2 du^2.
weights = [sp.Integer(-2)]*6 + [sp.Integer(-1)]*14 + [sp.Integer(-2)]*5
assert len(weights) == 25

def dot(x, y):
    return sum(wi*xi*yi for wi, xi, yi in zip(weights, x, y))

# The fourteen given representative vectors in N_f^vee.
h = [mk(s=basis_e(6, i, sp.Rational(1,2))) for i in range(1,6)]
gamma = mk(s=basis_e(6, 6, sp.Rational(1,4)))
delta1 = mk(z=basis_e(6, 1))
delta2 = mk(z=[sp.Rational(1,2)]*6)
alpha = mk(w=omega(1))
xi = []
for i in range(1,6):
    s = basis_e(6, i, sp.Rational(1,4))
    z = [sp.Integer(0)]*6
    for k in K[i-1]:
        z[k-1] -= sp.Rational(1,2)
    w = [sp.Integer(0)]*8
    for l in L[i-1]:
        w = add(w, scale(omega(l), sp.Rational(-1,2)))
    u = basis_e(5, i, sp.Rational(-1,4))
    xi.append(mk(s=s, z=z, w=w, u=u))

gens = {}
for i in range(5):
    gens[f'a{i+1}'] = h[i]
for i in range(5):
    gens[f'b{i+1}'] = xi[i]
gens['c'] = delta1
gens['d'] = delta2
gens['eg'] = gamma
gens['f'] = alpha
assert len(gens) == 14

# A Z-basis of T: six vectors for D_6, seven for A_7, and five for Z^5.
d6_basis = [add(basis_e(6,i), scale(basis_e(6,i+1), -1)) for i in range(1,6)]
d6_basis.append(add(basis_e(6,5), basis_e(6,6)))
a7_basis = [add(basis_e(8,i), scale(basis_e(8,i+1), -1)) for i in range(1,8)]
u_basis = [basis_e(5,i) for i in range(1,6)]
assert len(d6_basis) == 6 and len(a7_basis) == 7 and len(u_basis) == 5
for z in d6_basis:
    assert sum(z) % 2 == 0
for w in a7_basis:
    assert sum(w) == 0

def f_value(z, w, u):
    F1 = z[0]+z[1]+w[1]+w[3]+w[5]+w[7]+u[0]
    F2 = z[2]+z[3]+w[2]+w[3]+w[6]+w[7]+u[1]
    F3 = z[1]+z[3]+z[4]+w[4]+w[5]+w[6]+w[7]+u[2]
    return [F1,F2,F3,u[3],u[4],sp.Integer(0)]

# If t runs through a basis of T, then (2e_i;0) and (f(t);t) form a Z-basis
# of N_f: subtracting (f(t);t) leaves an element of 2S in the first summand.
n_f_basis = []
for i in range(1,7):
    n_f_basis.append(mk(s=scale(basis_e(6,i), 2)))
for z in d6_basis:
    n_f_basis.append(mk(s=f_value(z, vec(8), vec(5)), z=z))
for w in a7_basis:
    n_f_basis.append(mk(s=f_value(vec(6), w, vec(5)), w=w))
for u in u_basis:
    n_f_basis.append(mk(s=f_value(vec(6), vec(8), u), u=u))
assert len(n_f_basis) == 24

# This finite exact check proves every listed representative is in N_f^vee.
dual_pairings = 0
for x in gens.values():
    for n in n_f_basis:
        value = dot(x,n)
        assert value.is_integer, (x,n,value)
        dual_pairings += 1
assert dual_pairings == 336

coef = {f'a{i+1}': a[i] for i in range(5)}
coef.update({f'b{i+1}': b[i] for i in range(5)})
coef.update({'c':c, 'd':d, 'eg':eg, 'f':f})
X = [sum(coef[name]*gens[name][j] for name in gens) for j in range(25)]
Q = sp.expand(dot(X,X))
R = (-sp.Rational(1,2)*sum(x*x for x in a) - eg**2/sp.Integer(8)
     - sp.Rational(5,4)*(b[0]**2+b[1]**2) - sp.Rational(3,2)*b[2]**2
     - sp.Rational(1,4)*(b[3]**2+b[4]**2)
     - sp.Rational(1,2)*sum(a[i]*b[i] for i in range(5))
     - sp.Rational(1,2)*b[2]*(b[0]+b[1]) - c
     - sp.Rational(3,2)*d**2 - c*d - sp.Rational(7,8)*f**2
     + c*b[0] + d/sp.Integer(2)*(2*b[0]+2*b[1]+3*b[2])
     + f/sp.Integer(2)*(b[0]+b[1]+b[2]))
# The direct quadratic-form expansion differs from R only by c-c^2.
assert sp.expand(Q-R) == sp.expand(c-c**2)
assert sp.expand(Q-R).subs(c, 0) == 0
# c-c^2 = -c(c-1) is an even integer for every integer c, including negatives.
for integer_c in range(-20,21):
    assert int((Q-R).subs({c:integer_c, **{v:0 for v in list(a)+list(b)+[d,eg,f]}})) % 2 == 0

print('RESULT: ' + json.dumps({'dual_pairings_checked': dual_pairings, 'Q_minus_R': str(sp.expand(Q-R)), 'symbolic_identity_verified': True}, sort_keys=True))