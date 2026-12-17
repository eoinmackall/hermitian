import json
from itertools import product
from sympy import Matrix
G = [[4,6,0,0],[6,4,6,4],[0,6,4,0],[0,4,0,0]]
f=[4,-2,2,-3]
def dot(a,b): return sum(G[i][j]*a[i]*b[j] for i in range(4) for j in range(4))
x=[-5,2,-1,1]; u=[1,1,3,1]; v=[0,0,1,1]
found=None
R=range(-6,7)
for b3 in product(R,repeat=4):
    for b4 in product(R,repeat=4):
        M=Matrix([x,f,list(b3),list(b4)])
        d=M.det()
        if d in (1,-1):
            found=(list(b3),list(b4),int(d)); break
    if found: break
print(found)
b3,b4,d=found
M=Matrix([x,f,b3,b4]); assert abs(int(M.det()))==1
out={"det":int(M.det()),"b3":b3,"b4":b4,"xx":dot(x,x),"xf":dot(x,f),"ux":dot(u,x),"uf":dot(u,f),
     "vf":dot(v,f),"vu":dot(v,u),
     "Gf":[int(t) for t in (Matrix(G)*Matrix(f))],"Gx":[int(t) for t in (Matrix(G)*Matrix(x))],
     "Gu":[int(t) for t in (Matrix(G)*Matrix(u))]}
# re-verify conditions from these numbers
assert out["xx"]==-8 and out["xf"]==8 and out["ux"]%32==0 and out["uf"]%32==0
assert out["vf"]%16==4 and out["vu"]%4==2
print(json.dumps(out,sort_keys=True))
print("RESULT: " + json.dumps(out,sort_keys=True))
