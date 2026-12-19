import json
import sympy as sp
from sympy import Rational, symbols, simplify, expand
from fractions import Fraction

out = {}

# ---------- Part A: universal degree-4 character formula from Chern roots ----------
for n in (2,3,4,5,6):
    xs = symbols('x1:%d' % (n+1))
    c1 = sum(xs)
    c2 = sum(xs[i]*xs[j] for i in range(n) for j in range(i+1, n))
    ch_deg4 = Rational(1,2)*sum(x**2 for x in xs)
    assert simplify(ch_deg4 - (c1**2 - 2*c2)/2) == 0
out['A_degree4_chern_formula'] = 'ok'

# ---------- Part B: m_4 = [e^{-ell/2}ch(.)]_4 on virtual differences of bundles with L-valued forms ----------
l2, ce, cf = symbols('l2 ce cf')            # ell^2 , c2(E), c2(F)
a, b = symbols('a b', integer=True, nonnegative=True)

def m4(k, c2s):                              # rank 2k bundle, c1 = k*ell
    return expand((k**2*l2 - 2*c2s)/2 - (k*l2)/2 + (2*k)*l2/8)

mA, mB = m4(a, ce), m4(b, cf)
assert simplify(mA - (a*(2*a-1)*l2/4 - ce)) == 0          # = lemma Miner/6f8203's shape
out['B1_m4_of_bundle'] = str(mA)

m4v = expand(mA - mB)                                     # additive on KU^0
gen = expand(m4v - (a-b)*l2/4)                            # subtract (rk/2)*(ell^2/4)
assert simplify(gen - ((a-b)*(a+b-1)*l2/2 - ce + cf)) == 0
out['B2_general_shift'] = str(gen)

g1 = expand(gen.subs(a, b+1))                             # rk = 2  -> integral: b*ell^2 - c2E + c2F
assert g1 == expand(b*l2 - ce + cf)
r2 = expand(m4v.subs(a, b+1) - l2/4)                       # lemma eoinm/0721b4 for rk 2
assert r2 == expand(b*l2 - ce + cf)
out['B3_rank2_shift_integral'] = str(r2)

g2 = expand(gen.subs(a, b+2))                             # rk = 4 -> (2b+1)*ell^2 - c2E + c2F : integral
assert g2 == expand((2*b+1)*l2 - ce + cf)
r4 = expand(m4v.subs(a, b+2) - l2/2)                      # m_4(v) - (rk/2)(ell^2/4) = m_4(v) - ell^2/2
assert r4 == expand((2*b+1)*l2 - ce + cf)
out['B4_rank4_shift_integral'] = str(r4)

# ---------- Part C: model in Q with H = im H^4(Z) = Z ; u = ell^2/4, 2u integral, u not ----------
u = Fraction(1, 2)
assert (2*u).denominator == 1 and u.denominator != 1
for h in range(-9, 10):
    assert (u + h).denominator == 2      # rank 2: m_4 = u + integral  never integral -> v not in H_ell
for h in range(-9, 10):
    assert (2*u + h).denominator == 1    # rank 4: m_4 = ell^2/2 + integral  integral, no obstruction
out['C_model_contradiction'] = 'ok'

# ---------- Part D: subgroup G = rk(H_ell cap im F_+) with G<=2Z, 4 in G, 2 not in G  =>  G = 4Z ----------
cands = [n for n in range(1, 49) if 4 % n == 0]            # G = nZ with 4 in G  =>  n | 4
assert cands == [1, 2, 4]
kept = [n for n in cands if n % 2 == 0]                    # G = nZ subseteq 2Z  <=>  2 | n
assert kept == [2, 4]
final = [n for n in kept if not (2 % n == 0)]              # 2 not in G=nZ <=> n does not divide 2
assert final == [4]
out['D_subgroup'] = final

print("RESULT: " + json.dumps(out, sort_keys=True))
