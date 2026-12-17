import json
from math import gcd
G = [[4,6,0,0],[6,4,6,4],[0,6,4,0],[0,4,0,0]]
f = [4,-2,2,-3]
def dot(x,y):
    return sum(G[i][j]*x[i]*y[j] for i in range(4) for j in range(4))
h=[0,1,0,0]; v=[1,0,0,0]; u=[1,5,1,0]
# bilinear form values on basis
b = {(i,j):G[i][j] for i in range(4) for j in range(4)}
res={}
res["hh"]=dot(h,h); res["hf"]=dot(h,f); res["vf"]=dot(v,f); res["uf"]=dot(u,f)
res["uv"]=dot(u,v); res["uh"]=dot(u,h)
# independent formula f.x = 4a+16b-4c-8d for all x in a box  (from Gf = (4,16,-4,-8))
Gf=[sum(G[i][j]*f[j] for j in range(4)) for i in range(4)]
assert Gf==[4,16,-4,-8], Gf
import itertools
for c in itertools.product(range(-6,7),repeat=4):
    assert dot(list(c),f)==4*c[0]+16*c[1]-4*c[2]-8*c[3]
# non-membership: element of 2Lambda+Zh is 2m+k*h -> coords 1,3,4 even
for k in range(-5,6):
    for m in itertools.product(range(-5,6),repeat=4):
        e=[2*m[i]+k*h[i] for i in range(4)]
        assert e!=v
assert res["hh"]==4 and gcd(*[abs(t) for t in h])==1
assert res["hf"]%16==0 and res["vf"]%16==4 and res["uf"]%16==0
assert res["uv"]%4==2 and res["uh"]%32==0
print("RESULT: "+json.dumps({"h":h,"v":v,"u":u,"res":res,"Gf":Gf,"reduced":[{"u":[x%32 for x in u]},
      {"u_centered":[(x+16)%32-16 for x in u]}]}, sort_keys=True))
