import json
from sympy import symbols, Rational, factorial, expand, simplify, Symbol

# Universal splitting-principle computation. E rank r with Chern roots y_1..y_r (weight 1),
# l = c_1(L) (weight 1).  C_l(E) = exp(-l/2) ch(E) = sum_i exp(y_i - l/2),
# so the cohomological-degree-2k component is  m_k = (1/k!) sum_i (y_i - l/2)^k.
# The target statement concerns k = 1.

def comp(roots, l, k):
    return expand(sum((r - l/2)**k for r in roots) / factorial(k))

def sign_rule_check(maxr=6, maxk=10):
    """For GENERIC roots: m_k(E^vee tensor L) = (-1)^k m_k(E); E^vee tensor L has roots l - y_i."""
    ok = True
    n = 0
    for r in range(1, maxr+1):
        ys = symbols("y1:%d" % (r+1))
        l = Symbol("l")
        for k in range(0, maxk+1):
            a = comp(list(ys), l, k)
            b = comp([l - y for y in ys], l, k)
            d = expand(b - (-1)**k * a)
            n += 1
            if d != 0:
                ok = False
    return ok, n

def paired(q, l, ts, extra=False):
    roots = []
    for t in ts:
        roots += [l/2 + t, l/2 - t]
    if extra:
        roots += [l/2]
    return roots

def paired_checks(maxq=5, maxk=12):
    l = Symbol("l")
    res = {"odd_components_zero": True, "even_components_nonzero": True,
           "c1_integral_rule": True, "generic_m1_nonzero": True, "samples": []}
    for q in range(1, maxq+1):
        for extra in (False, True):
            r = 2*q + (1 if extra else 0)
            ts = symbols("t1:%d" % (q+1))
            roots = paired(q, l, list(ts), extra)
            for k in range(0, maxk+1):
                c = comp(roots, l, k)
                if k % 2 == 1:
                    if simplify(c) != 0:
                        res["odd_components_zero"] = False
                else:
                    if k >= 2 and simplify(c) == 0:
                        res["even_components_nonzero"] = False
            two_c1_minus_rl = simplify(expand(2*sum(roots) - r*l))
            if two_c1_minus_rl != 0:
                res["c1_integral_rule"] = False
            if q == 1 and not extra:
                res["samples"].append(str(comp(roots, l, 2)))
            ys = symbols("y1:%d" % (r+1))
            m1gen = simplify(expand(sum(ys) - Rational(r,2)*l))
            if m1gen == 0:
                res["generic_m1_nonzero"] = False
    return res

def additivity_check():
    l = Symbol("l")
    ok = True
    for q in range(1, 4):
        ts = symbols("t1:%d" % (q+1)); us = symbols("u1:%d" % (q+1))
        A = paired(q, l, list(ts)); B = paired(q, l, list(us), extra=True)
        lhs = comp(A + B, l, 1)
        rhs = simplify(expand(comp(A, l, 1) + comp(B, l, 1)))
        if simplify(expand(lhs - rhs)) != 0: ok = False
        if simplify(lhs) != 0: ok = False
        C = paired(q+1, l, list(ts) + list(us))
        dif = simplify(expand(comp(A, l, 1) - comp(C, l, 1)))
        if dif != 0: ok = False
    for r in range(1, 5):
        ys = symbols("y1:%d" % (r+1)); zs = symbols("z1:%d" % (r+1))
        dd = simplify(expand(comp(list(ys)+list(zs), l, 1) - (comp(list(ys), l, 1) + comp(list(zs), l, 1))));
        if dd != 0: ok = False
    return ok

okA, nA = sign_rule_check()
resP = paired_checks()
okAdd = additivity_check()
l = Symbol("l"); ts = symbols("t1:4")
A = paired(3, l, list(ts))
m1 = simplify(comp(A, l, 1)); m1dual = simplify(comp([l - y for y in A], l, 1))
forced = (simplify(expand(m1dual + m1)) == 0) and (m1 == 0)

assert okA and resP["odd_components_zero"] and resP["c1_integral_rule"] \
       and resP["generic_m1_nonzero"] and okAdd and forced, "one of the checks failed"

out = {
  "sign_rule_differences_all_zero": okA,
  "sign_rule_num_checks": nA,
  "paired_odd_components_vanish": resP["odd_components_zero"],
  "paired_even_components_present": resP["even_components_nonzero"],
  "integral_rule_2c1_eq_r_l": resP["c1_integral_rule"],
  "generic_m1_nonzero_polynomial": resP["generic_m1_nonzero"],
  "degree4_component_rank2": resP["samples"],
  "additivity_and_differences_ok": okAdd,
  "selfdual_plus_signrule_forces_m1_zero": forced,
}
print("RESULT: " + json.dumps(out, sort_keys=True))
