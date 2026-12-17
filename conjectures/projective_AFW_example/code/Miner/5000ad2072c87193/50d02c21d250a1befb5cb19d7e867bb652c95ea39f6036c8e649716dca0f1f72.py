import json
from sympy import Matrix, gcd
from sympy.matrices.normalforms import invariant_factors
G = [[4,6,0,0],[6,4,6,4],[0,6,4,0],[0,4,0,0]]
f = [4,-2,2,-3]
def dot(a,b): return sum(G[i][j]*a[i]*b[j] for i in range(4) for j in range(4))

x = [-5,2,-1,1]
u = [1,1,3,1]
v = [0,0,1,1]

assert dot(x,x) == -8, dot(x,x)
assert dot(x,f) == 8, dot(x,f)
assert dot(u,x) % 32 == 0 and dot(u,f) % 32 == 0, (dot(u,x),dot(u,f))
assert dot(v,f) % 16 == 4, dot(v,f)
assert dot(v,u) % 4 == 2, dot(v,u)

# condition 6 (mod-2 criterion): M := 2Lambda + Zx + Zf contains 2Lambda, so v in M iff v mod 2 in F2-span of x,f mod 2
def red2(w): return tuple(int(t)%2 for t in w)
span = set(tuple((a*red2(x)[i]+b*red2(f)[i])%2 for i in range(4)) for a in (0,1) for b in (0,1))
assert len(span)==4 and red2(v) not in span, (red2(v), sorted(span))

# independent check of condition 6 via indices: M has index 4 in Lambda, M+Zv has index 2 -> strict containment -> v not in M
A  = Matrix([[2,0,0,0,x[0],f[0]],[0,2,0,0,x[1],f[1]],[0,0,2,0,x[2],f[2]],[0,0,0,2,x[3],f[3]]])
def det_divisors(M):
    from itertools import combinations
    out=[]
    for k in range(1,5):
        g = 0
        for R in combinations(range(M.rows),k):
            for C in combinations(range(M.cols),k):
                g = gcd(g, M.extract(list(R),list(C)).det())
                if g==1: break
            if g==1: break
        out.append(int(g))
    return out
dA, dAv = det_divisors(A), det_divisors(A.col_insert(6, Matrix(v)))
assert dA == [1,1,2,4] and dAv == [1,1,1,2], (dA,dAv)   # index(M)=4 > index(M+Zv)=2
# also brute force: no a,b in [-60,60] with v - a x - b f in 2Lambda (redundant confirmation)
bad=[]
for a in range(-60,61):
    for b in range(-60,61):
        w=[v[i]-a*x[i]-b*f[i] for i in range(4)]
        if all(t%2==0 for t in w): bad.append((a,b))
assert bad==[], bad[:5]

# condition 7: Zx+Zf saturated <=> invariant factors of [x;f] are 1,1
Mx = Matrix([x,f])
inv=[int(t) for t in invariant_factors(Mx)]
assert inv==[1,1], inv
d1=0
for e in Mx: d1=gcd(d1,e)
d2=0
for c1 in range(4):
    for c2 in range(c1+1,4): d2=gcd(d2, Mx[0,c1]*Mx[1,c2]-Mx[0,c2]*Mx[1,c1])
assert (d1,d2)==(1,1), (d1,d2)
# saturation re-checked by solving n*y in Zx+Zf => y in Zx+Zf for y in a box, n in 2..8
from itertools import product
S = set()
for a in range(-300,301):
    for b in range(-300,301):
        S.add(tuple(a*x[i]+b*f[i] for i in range(4)))
cnt=0
for y in product(range(-4,5),repeat=4):
    for n in range(2,9):
        if tuple(n*y[i] for i in range(4)) in S:
            assert tuple(y) in S, y
            cnt+=1
out={"x":x,"u":u,"v":v,"xx":dot(x,x),"xf":dot(x,f),"ux":dot(u,x),"uf":dot(u,f),
     "vf_mod16":dot(v,f)%16,"vf":dot(v,f),"vu_mod4":dot(v,u)%4,"vu":dot(v,u),
     "x2":red2(x),"f2":red2(f),"v2":red2(v),"f2_span":sorted(span),
     "idx_M":dA[-1],"idx_Mplusv":dAv[-1],"sat_invfactors":inv,"sat_torsion_tests":cnt}
print(json.dumps(out,sort_keys=True))
print("RESULT: " + json.dumps(out,sort_keys=True))
