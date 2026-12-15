import json
G=[[4,6,0,0],[6,4,6,4],[0,6,4,0],[0,4,0,0]]
f=[4,-2,2,-3]; v=[1,0,0,0]; e2=[0,1,0,0]
def dot(a,b): return sum(a[i]*G[i][j]*b[j] for i in range(4) for j in range(4))
# f^2 = 0 sanity
assert dot(f,f)==0
assert dot(v,f)==4
Gf=[sum(G[i][j]*f[j] for j in range(4)) for i in range(4)]
assert Gf==[4,16,-4,-8]
# claim 2: x.f = sum x_i Gf_i, all Gf_i divisible by 4
assert all(c%4==0 for c in Gf)
# claim 3 with u = e_2
assert dot(e2,f)%16==0 and dot(v,e2)%4==2
RESULT={"Gf":Gf,"vdotf":dot(v,f),"fdotf":dot(f,f),"u":e2,"udotf":dot(e2,f),"vdotu":dot(v,e2)}
print("RESULT: "+json.dumps(RESULT,sort_keys=True))
