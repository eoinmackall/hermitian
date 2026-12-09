import json
# 1) Special case: W = O^2 ⊕ L^2, ch(W) = 2 + 2 e^t, C_l(W) = e^{-t/2}(2+2 e^t) = 4 cosh(t/2).
# t = ell in H^2: cohomological degree 2 per unit, so coefficient of t^k is the m_{2k} component.
R.<t> = PowerSeriesRing(QQ, default_prec=12)
S = exp(-t/2)*(2 + 2*exp(t))
comp = {k: S[k] for k in range(0,5)}
print("components m_0,m_2,m_4,m_6,m_8 of e^{-ell/2}ch(W):", comp)
assert comp[0]==QQ(4) and comp[1]==QQ(0) and comp[2]==QQ('1/2') and comp[3]==QQ(0)
assert (S - 4*cosh(t/2)).truncate()==0
# 2) General identity for split alternating hyperbolic bundle E ⊕ (E^vee ⊗ L), E of rank 2
# with Chern roots x1,x2: m_4 = c1^2 - 2 c2 - c1*ell + ell^2/2.
P.<x1,x2,e> = PolynomialRing(QQ)
m4 = (x1 - e/2)^2 + (x2 - e/2)^2          # degree-4 part of 2cosh(x1-e/2)+2cosh(x2-e/2)
c1, c2 = x1+x2, x1*x2
rhs = c1^2 - 2*c2 - c1*e + e^2/2
assert m4.rhs if False else (m4-rhs).is_zero()
print("general m4 identity: OK")
print("RESULT: " + json.dumps({"special_components":{str(k):str(v) for k,v in sorted(comp.items())},"general_m4_ok":True}, sort_keys=True))
