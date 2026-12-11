import json
# Final self-contained verification of the exhibited pair h, a (transcribed coordinates).
n=22
G=matrix(ZZ,n,n)
for k in range(3):
    G[2*k,2*k+1]=G[2*k+1,2*k]=1
E8=matrix(ZZ,[[ 2,-1, 0, 0, 0, 0, 0, 0],
              [-1, 2,-1, 0, 0, 0, 0, 0],
              [ 0,-1, 2,-1, 0, 0, 0,-1],
              [ 0, 0,-1, 2,-1, 0, 0, 0],
              [ 0, 0, 0,-1, 2,-1, 0, 0],
              [ 0, 0, 0, 0,-1, 2,-1, 0],
              [ 0, 0, 0, 0, 0,-1, 2, 0],
              [ 0, 0,-1, 0, 0, 0, 0, 2]])
for k in range(2): G[6+8*k:14+8*k,6+8*k:14+8*k]=-E8
h=vector(ZZ,[1,1,0,0,0,0]+[0]*16)
a=vector(ZZ,[1,0,2,1,0,0]+[0]*16)
d={}
d["hh"]=int(h*G*h); d["aa"]=int(a*G*a); d["ha"]=int(h*G*a)
assert (d["hh"],d["aa"],d["ha"])==(2,4,1)
# a in Zh+2Lambda?  (only m mod 2 matters)
d["a_notin"]=all(any((a-m*h)[i]%2 for i in range(n)) for m in range(2))
assert d["a_notin"]
hb=[x%2 for x in h]; ab=[x%2 for x in a]; ahb=[(a+h)[i]%2 for i in range(n)]
d["abar"]=[i for i,v in enumerate(ab) if v]; d["hbar"]=[i for i,v in enumerate(hb) if v]
d["a+hbar"]=[i for i,v in enumerate(ahb) if v]
assert ab not in ([0]*n, hb) and ahb not in ([0]*n, hb)
d["all_ok"]=True
print("RESULT: "+json.dumps(d,sort_keys=True))
