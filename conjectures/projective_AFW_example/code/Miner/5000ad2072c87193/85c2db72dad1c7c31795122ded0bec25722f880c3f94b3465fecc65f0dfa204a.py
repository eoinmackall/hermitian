import json
# final consolidated exact check of the three claims as stated
G=[[4,6,0,0],[6,4,6,4],[0,6,4,0],[0,4,0,0]]
f=[4,-2,2,-3]; v=[1,0,0,0]; u=[0,1,0,0]
def dot(a,b): return sum(a[i]*G[i][j]*b[j] for i in range(4) for j in range(4))
assert dot(v,f)==4
R=range(-30,31)
for x0 in R:
  for x1 in R:
    for x2 in R:
      for x3 in R:
        assert dot([x0,x1,x2,x3],f)%4==0
assert dot(u,f)%16==0 and dot(v,u)%4==2
print("RESULT: "+json.dumps({"all_three_claims":True,"example_u":u,"udotf":dot(u,f),"vdotu":dot(v,u),"box":"[-30,30]^4"},sort_keys=True))
