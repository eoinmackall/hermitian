import json
R.<b,c,y,w,x> = PolynomialRing(ZZ, 5)
# ---- rank 1 case: ch(v) = 1 + c + y  (c=ch_1, y=ch_2) ----
q1 = y - b*c/2 + b^2/8          # degree-4 component of exp(-b/2)*ch(v)
e1 = y - c^2/2                  # = ch_2 - ch_1^2/2  (integral by lemma dc5508)
lhs1 = 8*q1
rhs1 = b^2 + 4*(2*e1 + c^2 - b*c)
chk1 = expand(lhs1 - rhs1)
alt1 = (2*c - b)^2 + 8*e1
chk1b = expand(lhs1 - alt1)
chk1c = expand((2*c - b)^2 - (b^2 + 4*(c^2 - b*c)))
diff1 = lhs1 - b^2
div4_rank1 = all(coefficient % 4 == 0 for coefficient in diff1.coefficients())
integral_rank1 = all(coefficient in ZZ for coefficient in lhs1.coefficients())
# ---- rank 2 case (pitfall check): ch(v) = 2 + x + y ----
q2 = y - b*x/2 + b^2/4
lhs2 = expand(4*q2)
rhs2 = b^2 - 2*b*x + 2*x^2 + 4*(y - x^2/2)
chk2a = expand(lhs2 - rhs2)
diff2 = lhs2 - b^2
div4_rank2 = all(coefficient % 4 == 0 for coefficient in diff2.coefficients())
div2_rank2 = all(coefficient % 2 == 0 for coefficient in diff2.coefficients())
assert chk1 == 0 and chk1b == 0 and chk1c == 0, (chk1, chk1b, chk1c)
assert div4_rank1 and integral_rank1
assert chk2a == 0 and (not div4_rank2) and div2_rank2
RESULT = json.dumps({"r1_8q1_eq_b2_plus_4A": bool(chk1==0),
                     "r1_8q1_eq_sq2cmb_plus_8e": bool(chk1b==0),
                     "r1_sq2cmb_eq_b2_plus_4K": bool(chk1c==0),
                     "r1_8q1_minus_b2_div4": bool(div4_rank1),
                     "r1_8q1_integral": bool(integral_rank1),
                     "r2_4q2_identity": bool(chk2a==0),
                     "r2_4q2_minus_b2_div4": bool(div4_rank2),
                     "r2_4q2_minus_b2_div2": bool(div2_rank2),
                     "r2_bx_coeff": int(diff2.coefficient({b:1, x:1}))}, sort_keys=True)
print("RESULT: " + RESULT)
