import json, itertools
from sympy import Matrix, Rational, symbols, simplify

def S_set(P, ell, R, box=range(-9,10)):
    n = ell.rows; k = P.rows
    Pl = [[int(P[i,j]) for j in range(n)] for i in range(k)]
    el = [int(ell[i]) for i in range(n)]
    Pe = [sum(Pl[i][j]*el[j] for j in range(n)) for i in range(k)]
    out=[]
    for r in R:
        rhs=[r*a for a in Pe]
        algebraic = all(x % 2 == 0 for x in rhs)
        brute=False
        for xs in itertools.product(box, repeat=n):
            if [2*sum(Pl[i][j]*xs[j] for j in range(n)) for i in range(k)] == rhs:
                brute=True; break
        assert algebraic == brute, (r, rhs, algebraic, brute)
        if algebraic: out.append(r)
    return [int(a) for a in Pe], sorted(out)

R=list(range(-4,5)); ex=[]
P=Matrix([[0,1,0],[0,0,1]])
for comps,label in [([0,1,0],"e2"),([0,1,1],"e2+e3"),([1,2,1],"e1+2e2+e3"),([3,-1,2],"3e1-e2+2e3")]:
    Pe,S=S_set(P,Matrix(comps),R)
    assert not all(a%2==0 for a in Pe), label
    assert set(S)==set(r for r in R if r%2==0), (label,S)
    ex.append((label,Pe,S))
Pe,S=S_set(P,Matrix([1,2,0]),R)
assert all(a%2==0 for a in Pe) and S==R
ex.append(("EXCLUDED e1+2e2 (ell in NS+2H^2): odd ranks NOT ruled out",Pe,S))
Pe,S=S_set(Matrix([[0,1]]),Matrix([0,1]),R); assert set(S)==set(r for r in R if r%2==0)
ex.append(("Z^2, N=<e1>, ell=e2",Pe,S))
P2=Matrix([[3,-1,2,5]])
for comps in [[1,0,0,0],[0,1,0,0],[1,1,0,0],[2,1,0,0],[7,-3,2,1]]:
    Pe,S=S_set(P2,Matrix(comps),R)
    if all(a%2==0 for a in Pe): ex.append((str(comps)+" (excluded)",Pe,S)); continue
    assert set(S)==set(r for r in R if r%2==0)
    ex.append(("Z^4 P=(3,-1,2,5) ell="+str(comps),Pe,S))

# ---- character formulas: components of exp(-l/2)*ch(v), ch(v)=r+c1+c2+c3 ----
l,c1,c2,r=symbols('l c1 c2 r')
def tm(a,b):
    o={}
    for i,ci in a.items():
        for j,cj in b.items():
            if i+j<=3: o[i+j]=o.get(i+j,0)+ci*cj
    return o
E={0:Rational(1),1:-l/2,2:l**2/8,3:-l**3/48}
M=tm(E,{0:r,1:c1,2:c2,3:0})
assert simplify(M[0]-r)==0
assert simplify(M[1]-(c1-r*l/2))==0
assert simplify(M[2]-(c2-l*c1/2+r*l**2/8))==0
# rank-2 specialisation and the exponential check exp(l/2)*(c2-l c1/2+l^2/4) = correct
assert simplify(M[2].subs({r:2})-(c2-l*c1/2+l**2/4))==0
# sanity: v=[L] with c1(L)=l  -> exp(-l/2)ch(L)=exp(l/2), components 1, l/2, l^2/8, l^3/48
Mn=tm(E,{0:1,1:l,2:l**2/2,3:l**3/6})
EXPN={0:1,1:l/2,2:l**2/8,3:l**3/48}
for i in range(4): assert simplify(Mn[i]-EXPN[i])==0, (i,simplify(Mn[i]-EXPN[i]))
print("all checks passed")
print("RESULT: "+json.dumps({"examples":ex,"deg2":"ch1-(r/2)*l","deg4":"ch2-(l/2)*ch1+(r/8)*l^2",
    "exp_minus_l_over_2_ch(L)_equals_exp(l/2)":True},sort_keys=True))
