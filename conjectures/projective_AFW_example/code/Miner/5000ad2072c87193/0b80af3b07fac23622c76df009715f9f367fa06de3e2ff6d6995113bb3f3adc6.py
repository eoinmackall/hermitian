import sympy as sp, json
# Final independent check of the single load-bearing numeric fact: for the specific
# construction h_ab = tau_a^{-1} tau_b, the O^x-valued 2-cochain c_abc = h_ab h_bc h_ac^{-1}
# is the identity, and (as a consequence) the gerbe-transition isomorphisms
# psi_ab(x) = h_ab * x satisfy psi_ab o psi_bc = psi_ac on triple overlaps.
def run(n, seed):
    import random
    rnd = random.Random(seed)
    def R():  return sp.Rational(rnd.randint(-6,6))
    def invertible():
        while True:
            M = sp.Matrix(n,n,lambda i,j: R())
            if M.det() != 0: return M
    ok = True
    for _ in range(15):
        Ta,Tb,Tc = invertible(), invertible(), invertible()
        A = sp.Matrix(n,n,lambda i,j: R())
        hab,hbc,hac = Ta.inv()*Tb, Tb.inv()*Tc, Ta.inv()*Tc
        if sp.simplify(hab*hbc*hac.inv() - sp.eye(n)) != sp.zeros(n,n): ok = False
        # psi_ab o psi_bc = psi_ac  as maps x |-> h x
        x = sp.Matrix(n,1,[sp.Symbol(f"x{i}") for i in range(n)])
        lhs = sp.simplify(hab*(hbc*x)); rhs = sp.simplify(hac*x)
        if lhs != rhs: ok = False
        # psi is G-equivariant for the RIGHT G action on G (x |-> x g): psi(xg)=psi(x)g
        g = invertible()
        X = sp.Matrix(n,n,[sp.Symbol(f"X{i}") for i in range(n*n)])
        if sp.simplify(hab*(X*g) - (hab*X)*g) != sp.zeros(n,n): ok = False
        # alpha_b o psi_ab = alpha_a  where alpha_a(x) := phi_a . xbar ; reduce mod centre:
        # equivalent to phi_b(A) = phi_a(hab A hab^{-1})
        pa = lambda M: sp.simplify(Ta*M*Ta.inv())
        pb = lambda M: sp.simplify(Tb*M*Tb.inv())
        if sp.simplify(pb(A) - pa(hab*A*hab.inv())) != sp.zeros(n,n): ok = False
    return ok

out = {str(n): run(n, 777+n) for n in (1,2,3,4,6)}
assert all(out.values()), out
print("RESULT: " + json.dumps(out, sort_keys=True))
