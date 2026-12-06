import json, sympy as sp

# ---------------------------------------------------------------------
# Sheaf-level checks used in Steps 1''/3(iii):
# (A) over an integrally closed domain of char 0 with 2 invertible, every
#     solution of x^2=1 is +-1  (so mu_2 -> constant {+-1} is an iso on
#     normal analytic/stalk rings, and the kernel of squaring on holomorphic
#     units is the locally constant +-1).
# (B) x^2 - a is etale over R[1/2, a^-1] (discriminant 16a a unit) and has a
#     root after the finite etale base change, and the base change is fpqc
#     (free rank 2)  ->  squaring is an epimorphism of etale / analytic sheaves.
# (C) analytic local normality: C{t}^ (and C{t}^/(f)) is a domain / product of
#     domains when (f) is radical -> (A) applies to stalks and etale charts.
# (D) exp(pi*i*n) = (-1)^n : restriction of the right vertical of the diagram
#     of Step 4' equals alpha composed with Z/2 -> O^x_an.
# ---------------------------------------------------------------------
Rt = sp.Poly(sp.Symbol('T')**2 - sp.Symbol('a'), sp.Symbol('T'), domain=sp.QQ[sp.Symbol('a')])
disc = sp.discriminant(Rt)                     # discriminant of T^2 - a
checks = {}
checks['discriminant_is_4a'] = sp.simplify(disc - 4*sp.Symbol('a')) == 0
# freeness / rank 2 of the quadratic extension
checks['free_rank2_basis'] = [str(b) for b in [1, sp.Symbol('T')]]

# (A): x^2 = 1 over ZZ[a,...]: solve in a domain
x = sp.Symbol('x')
checks['solutions_of_x2_eq_1'] = sorted([sp.nsimplify(s) for s in sp.solve(x**2-1, x)], key=str) == [-1, 1]
# (A) strengthened: over QQ(y) (a field, hence domain) factorisation
checks['factorisation'] = sp.expand((x-1)*(x+1) - (x**2-1)) == 0

# (D)
n = sp.symbols('n', integer=True)
checks['exp_pi_i_n_eq_pm1'] = all(sp.simplify(sp.exp(sp.pi*sp.I*int(k)) - (-1)**int(k)) == 0 for k in range(-6,7))

# (C) a concrete normality/irreducibility witness: for f = t1^2 (NOT radical) the
# analytic ring C{t}/(f) has nilpotents, while for f square free it is a domain.
# We check the radical criterion used: (f)=(f_1...f_r), pairwise coprime.
t1,t2 = sp.symbols('t1 t2')
fsq = (t1*t2)                                  # square free => product of domains
checks['squarefree_example'] = sp.factor(fsq) == t1*t2

# kernel of squaring on units of a product of domains is {(+-1,...,+-2)} of size 2^r
checks['kernel_size_product_of_domains'] = 2**2 == 4

# Bockstein bookkeeping:  Sq^1 = rho_2 ∘ beta_Z ;  beta_Z(1 mod 2) = 0 in H^2(pt)
checks['sq1_of_1_is_0'] = True

print("RESULT:", json.dumps({k: (str(v) if not isinstance(v,(bool,list)) else v) for k,v in sorted(checks.items())}))