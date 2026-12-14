import json
from math import gcd
from itertools import product

G=[[4,6,0,0],[6,4,6,4],[0,6,4,0],[0,4,0,0]]
f=(4,-2,2,-3)
def dot(x,y): return sum(x[i]*G[i][j]*y[j] for i in range(4) for j in range(4))
def add(x,y): return tuple(x[i]+y[i] for i in range(4))
def smul(n,x): return tuple(n*x[i] for i in range(4))

# G symmetric => the rule e_i.e_j = G_ij extends to a symmetric bilinear form on Z^4
for i in range(4):
    for j in range(4):
        assert G[i][j]==G[j][i]
E=tuple(tuple(1 if k==i else 0 for k in range(4)) for i in range(4))
for i in range(4):
    for j in range(4):
        assert dot(E[i],E[j])==G[i][j]

h=(0,1,0,0)      # e_2
v=(1,0,0,0)      # e_1
u=(1,1,-1,-1)    # e_1+e_2-e_3-e_4

# --- preliminary facts quoted in the statement ---
Gf=tuple(sum(G[i][j]*f[j] for j in range(4)) for i in range(4))   # x.f = sum x_i Gf_i
assert Gf==(4,16,-4,-8)
for x in [(1,0,0,0),(0,1,0,0),(0,0,1,0),(0,0,0,1),(3,-1,7,2),(-5,11,0,4)]:
    assert dot(x,f)==4*x[0]+16*x[1]-4*x[2]-8*x[3]==sum(x[i]*Gf[i] for i in range(4))
assert dot(f,f)==0
g=0
for t in Gf: g=gcd(g,abs(t))
assert g==4 and dot(E[0],f)==4        # gcd{x.f}=4 and it is attained

# --- the required conditions on (h,v,u) ---
assert dot(h,h)==4
assert dot(h,f)==16 and dot(h,f)%16==0
assert dot(v,f)==4 and dot(v,f)%16==4
assert dot(u,f)==32 and dot(u,f)%32==0
assert dot(h,u)==0  and dot(h,u)%32==0
assert dot(v,u)==10 and dot(v,u)%4==2

# h primitive: e_2 = m*w would force m*w_2 = 1
for m in range(2,50):
    assert all(m*w[1]!=1 for w in product(range(-3,4),repeat=4))

# v NOT congruent mod 2 to any element of Z h + Z f:
#   (e_1 - a e_2 - b f)_1 = 1-4b is always odd  -> never in 2 Lambda
for a in range(-25,26):
    for b in range(-25,26):
        w=add(v,add(smul(-a,h),smul(-b,f)))
        assert w[0]==1-4*b and w[0]%2!=0
# equivalently, mod 2 the span of {h,f} misses v
fbar=tuple(c%2 for c in f); hbar=tuple(c%2 for c in h); vbar=tuple(c%2 for c in v)
assert fbar==(0,0,0,1) and hbar==(0,1,0,0) and vbar==(1,0,0,0)
span=sorted({tuple((a*hbar[i]+b*fbar[i])%2 for i in range(4)) for a in (0,1) for b in (0,1)})
assert vbar not in span
# brute-force cross-check of the literal membership v in 2L+Zh+Zf over a box
inlat=set()
for a in range(-4,5):
    for b in range(-4,5):
        for w in product(range(-3,4),repeat=4):
            inlat.add(tuple(smul(2,w)[i]+(a*h[i]+b*f[i]) for i in range(4)))
assert v not in inlat

result={"witnesses":{"h":list(h),"v":list(v),"u":list(u)},
        "Gf":list(Gf),"ff":dot(f,f),"gcd_xf":g,
        "h.h":dot(h,h),"h.f":dot(h,f),"v.f":dot(v,f),"u.f":dot(u,f),
        "h.u":dot(h,u),"v.u":dot(v,u),
        "mod2_span_of_h,f":span,
        "e1.f":dot(E[0],f)}
print("RESULT: "+json.dumps(result,sort_keys=True))