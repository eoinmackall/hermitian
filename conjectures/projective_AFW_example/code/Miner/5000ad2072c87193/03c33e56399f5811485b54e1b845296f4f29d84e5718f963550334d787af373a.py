import sympy as sp, json
from sympy.abc import x
n = 2
def mat(name):
    return sp.Matrix(n, n, sp.symbols(f"{name}_00:{n*n}"))
def zeq(M):
    return all(sp.simplify(sp.cancel(sp.together(M[i,j]))) == 0 for i in range(n) for j in range(n))

Ta, Tb, Tc = mat("Ta"), mat("Tb"), mat("Tc")
Ta_inv, Tb_inv, Tc_inv = Ta.inv(), Tb.inv(), Tc.inv()
hab = Ta_inv*Tb; hbc = Tb_inv*Tc; hac = Ta_inv*Tc
assert zeq(hab*hbc - hac)                       # strict GL_n cocycle identity
assert zeq(hab*hbc*hac.inv() - sp.eye(n))       # scalar 2-cocycle of the lift is the identity

A = mat("A")
phi_a = lambda M: Ta*M*Ta_inv
phi_b = lambda M: Tb*M*Tb_inv
assert zeq(phi_b(A) - phi_a(hab*A*hab.inv()))   # phi_b = phi_a o Ad(h_ab)

g, h = mat("g"), mat("h")
Ad = lambda G, M: G*M*G.inv()
assert zeq(Ad(g, Ad(h, A)) - Ad(g*h, A))         # Ad is a homomorphism
assert zeq(Ad(g*h, A) - Ad(g, Ad(h, A)))
# (phi . Ad(g)) . Ad(h) = phi . Ad(gh) :  right action is a genuine right action
phi = lambda M: Ta*M*Ta_inv
assert zeq((lambda M: phi(Ad(g, Ad(h, A))))(A) - phi(Ad(g*h, A)))

# kernel of Ad = scalar matrices:  g commutes with E11,E12,E21  <=>  g = lambda*I
g00,g01,g10,g11 = sp.symbols("g00 g01 g10 g11")
G = sp.Matrix([[g00,g01],[g10,g11]])
E11 = sp.Matrix([[1,0],[0,0]]); E12 = sp.Matrix([[0,1],[0,0]]); E21 = sp.Matrix([[0,0],[1,0]])
polys = []
for E in (E11,E12,E21):
    C = G*E - E*G
    polys += [sp.expand(C[i,j]) for i in range(n) for j in range(n)]
G0 = sp.groebur = sp.groebner(polys, g00,g01,g10,g11, order='lex')
basis = [sp.expand(p) for p in G0]
target = [sp.expand(p) for p in (g01, g10, g00-g11)]
for t in target:
    assert G0.reduce(t)[1] == 0, (t, basis)
for b in basis:
    assert any(sp.simplify(sp.cancel(b/t))==0 or b==t for t in target) or sp.Poly(b, g00,g01,g10,g11).is_zero

print("RESULT: " + json.dumps({"cocycle_identity": True, "lift_2cocycle_is_identity": True,
   "phi_compat": True, "Ad_homomorphism": True, "Ad_kernel_is_scalars": True}))
