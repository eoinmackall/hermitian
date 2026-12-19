import json
from sympy import Rational, symbols, expand, Poly, ZZ

c1, c2, c3, l, r = symbols('c1 c2 c3 l r')
GENS = [c1, c2, c3, l, r]
WDEG = {c1: 1, c2: 2, c3: 3, l: 1, r: 0}

def weight_decomp(expr):
    """dict: total weight -> sum of terms of that weight (deg c1=deg l=1, deg c2=2, deg c3=3, deg r=0)"""
    poly = Poly(expand(expr), *GENS)
    out = {}
    for mon, coeff in poly.terms():
        w = sum(e * WDEG[s] for e, s in zip(mon, GENS))
        term = coeff
        for e, s in zip(mon, GENS):
            term = term * s**e
        out[w] = out.get(w, Rational(0)) + term
    return out

def is_integral(expr, gens):
    """all coefficients in ZZ"""
    p = Poly(expand(expr), *gens)
    return all(cc in ZZ and cc.is_integer for cc in p.coeffs())

# Chern character of a rank-r bundle with Chern classes c1, c2, c3
ch0, ch1 = r, c1
ch2 = (c1**2 - 2*c2)/2
ch3 = (c1**3 - 3*c1*c2 + 3*c3)/6
ch = ch0 + ch1 + ch2 + ch3

# exp(-l/2) with l^4 = 0 (threefold: H^8 = 0)
expml = 1 - l/2 + l**2/8 - l**3/48
W = weight_decomp(ch * expml)
deg0, deg2, deg4, deg6 = (W.get(i, Rational(0)) for i in (0, 1, 2, 3))

checks = {}
checks['deg0_is_rank'] = expand(deg0 - r) == 0
checks['deg4_formula'] = expand(deg4 - (ch2 - ch1*l/2 + r*l**2/8)) == 0
checks['deg2_formula'] = expand(deg2 - (ch1 - r*l/2)) == 0
checks['deg6_formula'] = expand(deg6 - (ch3 - ch2*l/2 + ch1*l**2/8 - r*l**3/48)) == 0

sub = {r: 4, c1: 2*l}                     # rank 4 and ch_1(v)=2*ell (lemma 6b9361)
deg4_spec = expand(deg4.subs(sub))
ch2_spec = expand(ch2.subs(sub))
checks['deg4_rank4_is_ch2_minus_half_l2'] = expand(deg4_spec - (ch2_spec - l**2/2)) == 0
checks['deg4_rank4_eq_3over2_l2_minus_c2'] = expand(deg4_spec - (Rational(3,2)*l**2 - c2)) == 0

dbl = expand(2*deg4_spec)                 # 2 x the (2,2) degree-4 component
checks['doubled_deg4_eq_3l2_minus_2c2'] = expand(dbl - (3*l**2 - 2*c2)) == 0
checks['doubled_deg4_integral'] = is_integral(dbl, [c2, l])

checks['ch2_eq_2l2_minus_c2'] = expand(ch2_spec - (2*l**2 - c2)) == 0
checks['ch2_integral'] = is_integral(ch2_spec, [c2, l])
checks['ch2_minus_half_ch1sq_eq_minus_c2'] = expand(ch2 - ch1**2/2 + c2) == 0
checks['ch2_minus_half_ch1sq_integral'] = is_integral(ch2 - ch1**2/2, [c1, c2])

z = expand(2*ch2_spec - l**2)             # (2,2)-type AND integral: 3 l^2 - 2 c2
a = expand(ch2_spec - 2*l**2)             # dc5508 integrality defect: -c2
c = expand(a + 2*l**2)                    # hence ch2 itself is integral
checks['a_eq_minus_c2'] = expand(a + c2) == 0
checks['a_integral'] = is_integral(a, [c2, l])
checks['z_eq_3l2_minus_2c2'] = expand(z - (3*l**2 - 2*c2)) == 0
checks['z_integral'] = is_integral(z, [c2, l])
checks['c_eq_ch2'] = expand(c - ch2_spec) == 0
checks['key_decomposition_l2_eq_2c_minus_z'] = expand(l**2 - (2*c - z)) == 0
# 2c - z is 2 x an integral class minus the integral (2,2) class z
checks['2c_is_twice_integral'] = is_integral(2*c, [c2, l])

assert all(checks.values()), {k: v for k, v in checks.items() if not v}
result = {"checks": {k: bool(v) for k, v in sorted(checks.items())},
          "deg4_spec": str(deg4_spec), "doubled_deg4": str(dbl), "ch2_spec": str(ch2_spec),
          "a": str(a), "z": str(z), "c": str(c)}
print("RESULT: " + json.dumps(result, sort_keys=True))
