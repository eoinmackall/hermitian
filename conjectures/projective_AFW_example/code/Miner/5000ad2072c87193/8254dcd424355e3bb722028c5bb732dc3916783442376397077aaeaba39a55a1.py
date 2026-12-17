import json
from sympy import Matrix, gcd, ZZ
from sympy.matrices.normalforms import invariant_factors
G=[[4,6,0,0],[6,4,6,4],[0,6,4,0],[0,4,0,0]]; f=[4,-2,2,-3]
def dot(a,b): return sum(G[i][j]*a[i]*b[j] for i in range(4) for j in range(4))
x=[-5,2,-1,1]; u=[1,1,3,1]; v=[0,0,1,1]; b3=[-6,-6,-5,-6]; b4=[-6,-1,-4,0]
# pairings
Gf=[4,16,-4,-8]; Gx=[-8,-24,8,8]; Gu=[10,32,18,4]
assert dot(f and f,f)==0
flat=lambda M:[int(t) for t in M]
assert flat(Matrix(G)*Matrix(f))==Gf
assert flat(Matrix(G)*Matrix(x))==Gx
assert flat(Matrix(G)*Matrix(u))==Gu
assert dot(x,x)==sum(x[i]*Gx[i] for i in range(4))==-8
assert dot(x,f)==sum(x[i]*Gf[i] for i in range(4))==8
assert dot(u,x)==sum(u[i]*Gx[i] for i in range(4))==0
assert dot(u,f)==sum(u[i]*Gf[i] for i in range(4))==0
assert dot(v,f)==sum(v[i]*Gf[i] for i in range(4))==-12 and -12%16==4
assert dot(v,u)==sum(v[i]*Gu[i] for i in range(4))==22 and 22%4==2
# basis completion: det = -1 (hand check given in proof) and integer inverse
B=Matrix([x,f,b3,b4]); d=int(B.det()); assert d==-1, d
assert all(e.is_integer for e in B.inv())
# saturation of Zx+Zf
assert [int(t) for t in invariant_factors(Matrix([x,f]))]==[1,1]
# v not in M = 2Lambda+Zx+Zf : exhaustive over classes mod 16 (16 Lambda subset M so membership is mod-16)
M16=set()
gens=[tuple(2*e for e in [1 if k==j else 0 for j in range(4)]) for k in range(4)]+[tuple(t%16 for t in x),tuple(t%16 for t in f)]
from itertools import product
front=[(0,0,0,0)]; M16={(0,0,0,0)}
while front:
    nf=[]
    for a in front:
        for g in gens:
            b=tuple((a[i]+g[i])%16 for i in range(4))
            if b not in M16: M16.add(b); nf.append(b)
    front=nf
assert len(M16)==16**4//4, len(M16)   # |M/16L| = |L/16L|/|L/M| = 65536/4
assert tuple(t%16 for t in v) not in M16
print("all asserts passed")
print("RESULT: " + json.dumps({"x":x,"u":u,"v":v,"b3":b3,"b4":b4,"detB":d,"xx":-8,"xf":8,"ux":0,"uf":0,
  "vf":-12,"vu":22,"v_not_in_M16":True,"|M16|":4,"sat_inv":[1,1]},sort_keys=True))
