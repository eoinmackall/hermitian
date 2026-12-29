import json
mods=[2,2]+[4]*10+[8]*2
names=['D1','D2']+[f'H{i}' for i in range(1,6)]+[f'X{i}' for i in range(1,6)]+['C',"C'"]
idx={n:i for i,n in enumerate(names)}; N=len(names); zero=(0,)*N

def add(a,b): return tuple((x+y)%m for x,y,m in zip(a,b,mods))
def neg(a): return tuple((-x)%m for x,m in zip(a,mods))
def mul(k,a): return tuple((k*x)%m for x,m in zip(a,mods))
def gen(n):
 v=[0]*N; v[idx[n]]=1; return tuple(v)
def lin(v,rules):
 out=zero
 for n,i in idx.items():
  if v[i]: out=add(out,mul(v[i],rules[n]))
 return out
D1,D2=gen('D1'),gen('D2'); H=[None]+[gen(f'H{i}') for i in range(1,6)]; X=[None]+[gen(f'X{i}') for i in range(1,6)]; C,Cp=gen('C'),gen("C'")
xr={'D1':add(D1,mul(2,H[3])),'D2':add(add(D1,D2),mul(2,H[2])),'C':C,"C'":neg(Cp)}
for i in range(1,6): xr[f'H{i}']=H[i]
xr['X1']=add(add(neg(X[1]),H[1]),D1)
xr['X2']=add(add(add(neg(X[2]),mul(2,H[1])),neg(H[2])),D1)
xr['X3']=add(add(add(neg(X[3]),mul(2,H[1])),D1),D2)
for i in [4,5]: xr[f'X{i}']=add(neg(X[i]),H[i])
yr={'D1':D1,'D2':add(D2,mul(2,H[3])),'C':neg(C),"C'":Cp}
for i in range(1,6): yr[f'H{i}']=neg(H[i]); yr[f'X{i}']=add(X[i],neg(H[i]))
for label,rules in [('x',xr),('y',yr)]:
 for n in names: assert mul(mods[idx[n]],rules[n])==zero
u=[None]+[mul(2,H[i]) for i in range(1,6)]+[mul(4,C)]
Egens=[add(u[1],u[i]) for i in range(2,6)]
a=[None]*6
for c in range(1,6):
 v=zero
 for j in range(1,6):
  if j!=c: v=add(v,add(u[j],mul(2,X[j])))
 if c in [4,5]: v=add(v,mul(4,Cp))
 if c!=3: v=add(v,D1)
 a[c]=v; assert mul(2,v)==zero
assert add(add(add(add(a[1],a[2]),a[3]),a[4]),a[5])==zero
# A[2] bitmask
bn=['D1','D2']+[f'2H{i}' for i in range(1,6)]+[f'2X{i}' for i in range(1,6)]+['4C',"4C'"]
def mask(v):
 bits=[v[idx['D1']],v[idx['D2']]]+[v[idx[f'H{i}']]//2 for i in range(1,6)]+[v[idx[f'X{i}']]//2 for i in range(1,6)]+[v[idx['C']]//4,v[idx["C'"]]//4]
 return sum(int(b)<<i for i,b in enumerate(bits))
def rank2(ms):
 b={}
 for m in ms:
  while m:
   p=m.bit_length()-1
   if p in b:m^=b[p]
   else:b[p]=m;break
 return len(b)
assert rank2([mask(z) for z in u[1:]])==6
assert rank2([mask(z) for z in Egens])==4
assert rank2([mask(z) for z in u[1:]+a[1:]])==10
# D rank in A/U; only D1, 2X_i, 4C' coordinates occur.
def qmask(v): return (v[idx['D1']] | sum((v[idx[f'X{i}']]//2)<<(i) for i in range(1,6)) | ((v[idx["C'"]]//4)<<6))
assert rank2([qmask(a[c]) for c in range(1,6)])==4
# P/E basis a1,...,a4,w1=2H1,w2=4C.
Pbasis=a[1:5]+[u[1],u[6]]
assert rank2([mask(z) for z in Pbasis+Egens])==10

def quo_coords(v):
 # Solve in Pbasis + Egens over F2, using 13 row equations.
 gens=Pbasis+Egens; ms=[mask(z) for z in gens]; tar=mask(v)
 rows=[[ (ms[j]>>rb)&1 for j in range(len(gens))]+[(tar>>rb)&1] for rb in range(13)]
 r=0; piv=[]
 for col in range(len(gens)):
  p=next((k for k in range(r,len(rows)) if rows[k][col]),None)
  if p is None: continue
  rows[r],rows[p]=rows[p],rows[r]
  for k in range(len(rows)):
   if k!=r and rows[k][col]: rows[k]=[aa^bb for aa,bb in zip(rows[k],rows[r])]
  piv.append(col); r+=1
 assert not any(all(x==0 for x in row[:-1]) and row[-1] for row in rows)
 sol=[0]*len(gens)
 for k,col in enumerate(piv): sol[col]=rows[k][-1]
 rec=zero
 for lam,g in zip(sol,gens):
  if lam: rec=add(rec,g)
 assert rec==v
 return sol[:6]
for j,b in enumerate(Pbasis): assert quo_coords(b)==[int(k==j) for k in range(6)]
for e in Egens: assert quo_coords(e)==[0]*6

def action(rules):
 cols=[quo_coords(lin(v,rules)) for v in Pbasis]
 return [[cols[j][i] for j in range(6)] for i in range(6)]
def apply(M,v):
 out=[0]*6
 for j in range(6):
  if v[j]:
   for i in range(6):out[i]^=M[i][j]
 return out
def inv(M):
 n=6; A=[M[i][:]+[int(i==j) for j in range(n)] for i in range(n)]
 for c in range(n):
  p=next(r for r in range(c,n) if A[r][c]); A[c],A[p]=A[p],A[c]
  for r in range(n):
   if r!=c and A[r][c]:A[r]=[a^b for a,b in zip(A[r],A[c])]
 return [row[n:] for row in A]
def mulmat(A,B): return [[sum(A[i][k]*B[k][j] for k in range(6))%2 for j in range(6)] for i in range(6)]
Mx,My=action(xr),action(yr); I=[[int(i==j) for j in range(6)] for i in range(6)]
assert mulmat(Mx,inv(Mx))==I and mulmat(My,inv(My))==I
print('Mx'); [print(r) for r in Mx]
print('My'); [print(r) for r in My]
for label,rules in [('x',xr),('y',yr)]:
 for c in range(1,6):
  delta=add(a[c],lin(a[c],rules))
  # E elements have only 2H_j coordinates. lambda_i is the 2H_i coordinate for i>=2.
  lambdas=[delta[idx[f'H{i}']]//2 for i in range(2,6)]
  first=delta[idx['H1']]
  assert first==2*(sum(lambdas)%2)
  assert all(delta[idx[n]]==0 for n in ['D1','D2','C',"C'"])
  assert all(delta[idx[f'X{i}']]==0 for i in range(1,6))
  assert all(delta[idx[f'H{i}']]==2*lambdas[i-2] for i in range(2,6))
  rebuilt=zero
  for lam,i in zip(lambdas,range(2,6)):
   if lam: rebuilt=add(rebuilt,Egens[i-2])
  assert rebuilt==delta
  print(label,'c=',c,'lambda(e2..e5)=',lambdas,'delta_Hcoords=',[delta[idx[f'H{i}']] for i in range(1,6)])
def rank_rows(V):
 rows=[v[:] for v in V]; r=0
 for c in range(6):
  p=next((k for k in range(r,len(rows)) if rows[k][c]),None)
  if p is None:continue
  rows[r],rows[p]=rows[p],rows[r]
  for k in range(len(rows)):
   if k!=r and rows[k][c]:rows[k]=[a^b for a,b in zip(rows[k],rows[r])]
  r+=1
 return r
def coords(bits):
 out=[]
 for c in range(4):
  v=[0]*6;v[c]=1;v[4]=(bits>>(2*c))&1;v[5]=(bits>>(2*c+1))&1;out.append(v)
 return out
def invariant(M,V): return all(rank_rows(V+[apply(M,v)])==4 for v in V)
sol=[]
for bits in range(256):
 V=coords(bits)
 if invariant(Mx,V) and invariant(My,V):sol.append(bits)
print('count',len(sol)); print('all',sol)
assert len(sol)==256
print('RESULT: '+json.dumps({'count':len(sol),'P_rank':10,'D_rank':4,'total_complements':256},sort_keys=True))
