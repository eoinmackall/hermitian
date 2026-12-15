import json
from sage.all import *

K = CyclotomicField(4)
I = K.gen()
assert I^2 == -1
assert (I^4 == 1) and (I^2 != 1) and (I != 1)
assert ((-I)^2 == -1) and ((-I)^4 == 1) and ((-I)^2 != 1)

R.<x0,x1,x2,x3> = PolynomialRing(K)
X = [x0,x1,x2,x3]

def D(v): return diagonal_matrix(K, v)
g1 = D([ I, -I, 1, 1])
g2 = D([ 1,  I, -I, 1])
mI = D([-1,-1,-1,-1])
Id = identity_matrix(K,4)

def key(M): return " ".join(str(e) for e in M.list())

# ---- corrected normal form (star') ----
def star(a,b,c):
    return D([(-1)^c * I^a, (-1)^c * (-I)^a * I^b, (-1)^c * (-I)^b, (-1)^c])

res = {}
res['star_prime_all_32'] = all(star(a,b,c) == mI^c * g1^a * g2^b
                               for a in range(4) for b in range(4) for c in range(2))
def old(a,b,c):
    return D([(-1)^c * I^a, (-1)^c * (-I)^(a+b), (-1)^c * (-I)^b, (-1)^c])
res['old_formula_num_fail'] = int(sum(1 for a in range(4) for b in range(4) for c in range(2)
                                  if old(a,b,c) != mI^c*g1^a*g2^b))
res['old_fails_at_010'] = bool(old(0,1,0) != g2)
res['old_fails_at_110'] = bool(old(1,1,0) != g1*g2)
res['star_consistent_g1g2'] = bool(star(1,1,0) == g1*g2 == g2*g1)
res['star_consistent_g2']   = bool(star(0,1,0) == g2)

# ---- closure of Gamma and H ----
def closure(gs):
    seen={key(Id)}; frontier=[Id]
    while frontier:
        nxt=[]
        for h in frontier:
            for g in gs:
                m=h*g; k=key(m)
                if k not in seen: seen.add(k); nxt.append(m)
        frontier=nxt
    return seen

keys_Gamma = closure([g1,g2,mI])
keys_H = closure([g1,g2])
Gamma = [matrix(K,4,4,[K(s) for s in k.split()]) for k in keys_Gamma]
res['order_Gamma'] = len(keys_Gamma)
res['order_H'] = len(keys_H)
res['mI_in_H'] = bool(key(mI) in keys_H)
res['abelian'] = all(a*b == b*a for a in Gamma for b in Gamma)
res['mI_order_2'] = bool(mI*mI == Id and mI != Id)
res['g1_order_4'] = bool(g1^4 == Id and g1^2 != Id)
res['g2_order_4'] = bool(g2^4 == Id and g2^2 != Id)

nf_keys = set(key(star(a,b,c)) for a in range(4) for b in range(4) for c in range(2))
res['normal_forms_distinct_32'] = bool(len(nf_keys) == 32)
res['normal_forms_equal_Gamma'] = bool(nf_keys == set(keys_Gamma))
res['H_normal_forms_distinct_16'] = bool(len(set(key(g1^a*g2^b) for a in range(4) for b in range(4))) == 16)
res['all_diagonal'] = all(M.is_diagonal() for M in Gamma)
res['entries_in_mu4_plus0'] = all(e in [0,1,-1,I,-I] for M in Gamma for e in M.list())
res['nonzero_entries_4th_roots'] = all(e^4 == 1 for M in Gamma for e in M.list() if e != 0)
res['each_diag_entry_eq_pm1_times_power_of_i'] = all(
    any(M[i,i] == s*I^t for s in (1,-1) for t in range(4)) for M in Gamma for i in range(4))
res['each_entry_in_mu4_or_zero'] = all(e == 0 or e^4 == 1 for M in Gamma for e in M.list())

# ---- determinants, two independent routes ----
res['det_g1'] = str(det(g1)); res['det_g2'] = str(det(g2)); res['det_mI'] = str(det(mI))
res['all_det_1'] = all(det(M) == 1 for M in Gamma)
# via the product of the entries of (star')
def entryproduct_star(a,b,c):
    d = star(a,b,c); return prod(d[i,i] for i in range(4))
res['star_entry_product_all_1'] = all(entryproduct_star(a,b,c) == 1
                                      for a in range(4) for b in range(4) for c in range(2))
res['star_entry_product_eq_det'] = all(entryproduct_star(a,b,c) == det(mI^c*g1^a*g2^b)
                                        for a in range(4) for b in range(4) for c in range(2))
# the pairings actually available in (star')
res['pairing_check'] = all((-1)^(4*c) * (I*(-I))^a * (I*(-I))^b == 1
                           for a in range(4) for b in range(4) for c in range(2))
# the OLD (wrong) product: shows it is NOT identically 1
res['old_product_values'] = sorted(set(str(I^a * (-I)^(a+b) * (-I)^b)
                                       for a in range(4) for b in range(4)))

# ---- scalars in Gamma ----
scalars = [key(M) for M in Gamma
           if all(M[i,j] == 0 for i in range(4) for j in range(4) if i != j)
           and all(M[i,i] == M[0,0] for i in range(4))]
res['scalars_are_pmI'] = bool(set(scalars) == set([key(Id), key(mI)]))

# ---- projective image ----
def pkey(M):
    a = key(M); b = key(-M); return min(a,b)
Pimg = set(pkey(M) for M in Gamma)
res['order_PGL_image'] = len(Pimg)
def pclosure(gs):
    s = {pkey(Id)}; frontier=[Id]
    while frontier:
        nxt=[]
        for h in frontier:
            for g in gs:
                m=h*g; k=pkey(m)
                if k not in s: s.add(k); nxt.append(m)
        frontier=nxt
    return s
cl = pclosure([g1,g2])
res['order_pgen_g1g2'] = len(cl)
res['PGL_image_equals_pgen'] = bool(Pimg == cl)
res['pgen_order_g1'] = min(n for n in range(1,9) if pkey(g1^n) == pkey(Id))
res['pgen_order_g2'] = min(n for n in range(1,9) if pkey(g2^n) == pkey(Id))
res['image_abelian'] = all(pkey(a*b) == pkey(b*a) for a in Gamma for b in Gamma)
res['image_exp_4'] = all(M^4 in [Id, -Id] for M in Gamma)
res['image_not_exp_2'] = (not all(M^2 in [Id, -Id] for M in Gamma))
# injectivity of (a,b) -> [g1^a g2^b] from (Z/4)^2 : only a=b=0 gives a scalar
def is_scalar(M):
    return all(M[i,j] == 0 for i in range(4) for j in range(4) if i != j) and \
           all(M[i,i] == M[0,0] for i in range(4))
res['only_trivial_relation_projectively'] = sorted([(a,b) for a in range(4) for b in range(4)
                                                    if is_scalar(g1^a*g2^b)])

# ---- invariants, both action conventions ----
F = x0^4 + x1^4 + x2^4 + x3^4
P = x0*x1*x2*x3
def act(M, poly):
    v = [sum(M[i,j]*X[j] for j in range(4)) for i in range(4)]
    return poly(*v)
def act_inv(M, poly):
    Mi = M.inverse()
    v = [sum(Mi[i,j]*X[j] for j in range(4)) for i in range(4)]
    return poly(*v)
res['F_fixed_all'] = all(act(M,F) == F for M in Gamma)
res['P_fixed_all'] = all(act(M,P) == P for M in Gamma)
res['F_fixed_all_invconv'] = all(act_inv(M,F) == F for M in Gamma)
res['P_fixed_all_invconv'] = all(act_inv(M,P) == P for M in Gamma)
res['F_fixed_gens'] = [bool(act(g,F)==F) for g in (g1,g2,mI)]
res['P_fixed_gens'] = [bool(act(g,P)==P) for g in (g1,g2,mI)]
# entrywise fourth-power identity behind the F claim
res['entry_fourth_powers_trivial'] = all(M[i,i]^4 == 1 for M in Gamma for i in range(4))
# multiplier on P equals det M
res['P_multiplier_eq_det'] = all(act(M,P) == det(M)*P for M in Gamma)

# ---- asserts ----
assert res['star_prime_all_32']
assert res['old_formula_num_fail'] == 16
assert res['old_fails_at_010'] and res['old_fails_at_110']
assert res['star_consistent_g1g2'] and res['star_consistent_g2']
assert res['order_Gamma'] == 32
assert res['order_H'] == 16
assert not res['mI_in_H']
assert res['abelian']
assert res['mI_order_2'] and res['g1_order_4'] and res['g2_order_4']
assert res['normal_forms_distinct_32'] and res['normal_forms_equal_Gamma']
assert res['H_normal_forms_distinct_16']
assert res['all_diagonal'] and res['entries_in_mu4_plus0'] and res['nonzero_entries_4th_roots']
assert res['each_diag_entry_eq_pm1_times_power_of_i']
assert res['each_entry_in_mu4_or_zero']
assert res['det_g1'] == '1' and res['det_g2'] == '1' and res['det_mI'] == '1'
assert res['all_det_1']
assert res['star_entry_product_all_1'] and res['star_entry_product_eq_det'] and res['pairing_check']
assert res['old_product_values'] == ['-1', '1']
assert res['scalars_are_pmI']
assert res['order_PGL_image'] == 16
assert res['PGL_image_equals_pgen'] and res['order_pgen_g1g2'] == 16
assert res['pgen_order_g1'] == 4 and res['pgen_order_g2'] == 4
assert res['image_abelian'] and res['image_exp_4'] and res['image_not_exp_2']
assert res['only_trivial_relation_projectively'] == [(0,0)]
assert res['F_fixed_all'] and res['P_fixed_all']
assert res['F_fixed_all_invconv'] and res['P_fixed_all_invconv']
assert all(res['F_fixed_gens']) and all(res['P_fixed_gens'])
assert res['entry_fourth_powers_trivial']
assert res['P_multiplier_eq_det']
print("RESULT: " + json.dumps(res, sort_keys=True))
