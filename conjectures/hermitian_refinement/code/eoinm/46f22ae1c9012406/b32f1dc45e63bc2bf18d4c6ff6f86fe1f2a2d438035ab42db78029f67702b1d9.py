import json
import sympy as sp

sqrt3 = sp.sqrt(3)
I = sp.I
r = sp.Symbol('r')   # placeholder for sqrt3, treated as Q-linearly independent

tau1 = I
tau2 = (-1 + I*sqrt3)/2

def ac(tau):
    a = sp.conjugate(tau)/(sp.conjugate(tau)-tau)
    c = 1/(tau - sp.conjugate(tau))
    return sp.simplify(a), sp.simplify(c)

a1,c1 = ac(tau1)
a2,c2 = ac(tau2)
assert a1 == sp.Rational(1,2), a1
assert c1 == -I/2, c1
assert sp.simplify(a2 - (sp.Rational(1,2) - I*sqrt3/6)) == 0, a2
assert sp.simplify(c2 - (-I*sqrt3/3)) == 0, c2

# consistency: x = a dz + conj(a) dbar_z, y = c dz + conj(c) dbar_z with dz = x + tau*y
for (aa,cc,tt) in [(a1,c1,tau1),(a2,c2,tau2)]:
    # x = a dz + conj(a) dbar z  with dz = x + tau*y  ==>  a+conj(a)=1, a*tau+conj(a)*conj(tau)=0
    assert sp.simplify(aa + sp.conjugate(aa) - 1) == 0, ('a+conj a', aa)
    assert sp.simplify(aa*tt + sp.conjugate(aa)*sp.conjugate(tt)) == 0
    # y = c dz + conj(c) dbar z  ==>  c+conj(c)=0, c*tau+conj(c)*conj(tau)=1
    assert sp.simplify(cc + sp.conjugate(cc)) == 0, ('c+conj c', cc)
    assert sp.simplify(cc*tt + sp.conjugate(cc)*sp.conjugate(tt) - 1) == 0

p11 = sp.expand(a1*a2); p12 = sp.expand(a1*c2); p21 = sp.expand(c1*a2); p22 = sp.expand(c1*c2)
assert sp.simplify(p11 - (sp.Rational(1,4) - I*sqrt3/12)) == 0, p11
assert sp.simplify(p12 - (-I*sqrt3/6)) == 0, p12
assert sp.simplify(p21 - (-sqrt3/12 - I/4)) == 0, p21
assert sp.simplify(p22 - (-sqrt3/6)) == 0, p22

m = sp.symbols('m11 m12 m21 m22', rational=True)
lam = m[0]*p11 + m[1]*p12 + m[2]*p21 + m[3]*p22
RE = sp.simplify(sp.re(lam)); IM = sp.simplify(sp.im(lam))
# express RE, IM as polynomials in sqrt3 of degree <=1 with rational coefficients in m
REp = sp.expand(RE.subs(sqrt3, r)); IMp = sp.expand(IM.subs(sqrt3, r))
REp = sp.simplify(sp.expand(REp)); IMp = sp.simplify(sp.expand(IMp))
RE0 = sp.simplify(sp.expand(REp.subs(r,0))); RE1 = sp.simplify(sp.expand((REp - REp.subs(r,0))/r))
IM0 = sp.simplify(sp.expand(IMp.subs(r,0))); IM1 = sp.simplify(sp.expand((IMp - IMp.subs(r,0))/r))
# check no residual r dependence
assert sp.simplify(REp - (RE0 + RE1*r)) == 0
assert sp.simplify(IMp - (IM0 + IM1*r)) == 0
rows=[]
for e in (RE0, RE1, IM0, IM1):
    rows.append([sp.nsimplify(sp.expand(e).coeff(m[i],1)) for i in range(4)])
Mq = sp.Matrix(rows)
detq = sp.simplify(Mq.det())
assert detq != 0, (Mq, detq)

Mrev = sp.Matrix([[sp.Rational(1,4),0,0,0],
                  [0,0,sp.Rational(-1,4),0],
                  [sp.Rational(-1,12),sp.Rational(-1,6),0,0],
                  [0,0,sp.Rational(-1,12),sp.Rational(-1,6)]])
detrev = sp.simplify(Mrev.det())
assert abs(detrev) == sp.Rational(1,576), detrev
# Mq rows should be, up to ordering/sign, the same four linear functionals as Mrev rows
def rowset(M):
    out=set()
    for i in range(4):
        v = tuple(sp.nsimplify(sp.together(x)) for x in list(M.row(i)))
        # normalize sign
        nz = [x for x in v if x != 0]
        if nz and nz[0] < 0: v = tuple(-x for x in v)
        out.add(v)
    return out
assert rowset(Mq) == rowset(Mrev), (rowset(Mq), rowset(Mrev))
# and that Mq*m == 0  <=>  lambda = 0 for rational m  (i.e. lambda's real and imag parts vanish)
sol = Mq.nullspace()
assert sol == [], sol

# |a1*a2|^2 = 1/12
assert sp.simplify(p11*sp.conjugate(p11) - sp.Rational(1,12)) == 0

# graded ring check:  odd generators x1,y1,x2,y2 (exterior) times polynomial g (degree 2, g^2=0 since H^4(P^1)=0)
names = ['x1','y1','x2','y2']
def mul(A,B):
    out={}
    for (sa,ga),ca in A.items():
        for (sb,gb),cb in B.items():
            sign=1
            for yb in sb:
                for xa in sa:
                    if names.index(yb) < names.index(xa): sign=-sign
            s = list(sa)+[t for t in sb if t not in sa]
            if len(s)!=len(sa)+len(sb): continue          # repeated odd generator -> 0
            if ga+gb >= 2: continue                        # g^2 = 0
            key=(tuple(sorted(s,key=names.index)), ga+gb)
            out[key]=out.get(key,0)+sign*ca*cb
    return {k:v for k,v in out.items() if v!=0}
U  = {(('x1','x2'),0):1}
G  = {((),1):1}
ELL1 = {(('x1','x2'),0):1, ((),1):2}
assert mul(U,U) == {}                     # u^2 = 0
assert mul(U,G) == mul(G,U)               # u and g commute (both even degree)
assert mul(ELL1,ELL1) == {k:4*v for k,v in mul(U,G).items()}   # ell_1^2 = 4 u g

# Kunneth ranks: H^2(X,Z) free of rank 7
rk = 1 + 4 + 1 + 1
assert rk == 7

res = {"a1":str(a1),"c1":str(c1),"a2":str(a2),"c2":str(c2),
       "p11":str(sp.simplify(p11)),"p12":str(sp.simplify(p12)),
       "p21":str(sp.simplify(p21)),"p22":str(sp.simplify(p22)),
       "matrix_rows":[[str(x) for x in list(Mq.row(i))] for i in range(4)],
       "det_reviser":str(detrev),"det_extracted":str(detq),
       "abs_a1a2_sq":str(sp.Rational(1,12)),
       "u_sq_zero":True,"ell1_sq_eq_4ug":True,"rank_H2":7,"all_ok":True}
print("RESULT: " + json.dumps(res, sort_keys=True))
