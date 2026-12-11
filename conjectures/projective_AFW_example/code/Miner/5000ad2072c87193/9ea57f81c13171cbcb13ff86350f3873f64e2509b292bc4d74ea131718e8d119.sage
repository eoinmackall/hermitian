import json
G = Matrix(ZZ, [[4,6,0,0],[6,4,6,4],[0,6,4,0],[0,4,0,0]])
f = vector(ZZ,[4,-2,2,-3])
E = [vector(ZZ,[1,0,0,0]),vector(ZZ,[0,1,0,0]),vector(ZZ,[0,0,1,0]),vector(ZZ,[0,0,0,1])]
def dot(x,y): return ZZ(x*G*y)
F = ZZ**4
h = -E[1]; v = E[0]; u = vector(ZZ,[-1,1,-1,2])
for i in range(4):
    for j in range(4):
        assert dot(E[i],E[j])==G[i,j]
assert dot(f,f)==0
assert dot(h,h)==4
assert gcd([int(x) for x in h])==1
assert dot(h,f)%16==0
assert dot(u,h)==0
assert dot(u,f)%16==0
assert dot(v,f)%16==4
assert dot(v,u)%4==2
# non-membership, rigorous: v in 2L+Zh+Zf  <=>  v mod 2 in span_{F2} of h,f in (Z/2)^4
m = lambda x: vector(GF(2),[int(t)%2 for t in x])
W = VectorSpace(GF(2),4)
assert m(v) not in W.span([m(h),m(f)])
# and exhaustive check over a box as a second confirmation
bad=[]
for a in range(-4,5):
  for b in range(-4,5):
    for c in range(-4,5):
      for d in range(-4,5):
        for p in range(-7,8):
          for q in range(-7,8):
            if 2*vector(ZZ,[a,b,c,d])+p*h+q*f == v: bad.append(1)
assert bad==[]
M = Matrix(ZZ,[list(h),list(f)])
assert rank(M)==2 and M.elementary_divisors()==[1,1]
info={"h":[int(x) for x in h],"v":[int(x) for x in v],"u":[int(x) for x in u],
 "hh":int(dot(h,h)),"hf":int(dot(h,f)),"uh":int(dot(u,h)),"uf":int(dot(u,f)),
 "vf":int(dot(v,f)),"vu":int(dot(v,u)),"vv":int(dot(v,v)),"uu":int(dot(u,u)),
 "uhf":[int(dot(u,h)),int(dot(u,f))],
 "ed":[int(t) for t in M.elementary_divisors()],"detG":int(G.det()),"ff":int(dot(f,f))}
print(info)
RESULT=json.dumps(info)
print("RESULT: "+RESULT)
