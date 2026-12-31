import itertools, json, collections
G=[(i,j) for j in range(2) for i in range(4)]
def add(a,b):return ((a[0]+b[0])%4,(a[1]+b[1])%2)
def neg(a):return ((-a[0])%4,(-a[1])%2)
X=(1,0);Y=(0,1)
def subgroup(gens):
 S={(0,0)};changed=True
 while changed:
  changed=False
  for a in list(S):
   for b in gens:
    c=add(a,b)
    if c not in S:S.add(c);changed=True
 return S
Hs=[subgroup([X]),subgroup([(2,0),Y]),subgroup([add(X,Y)]),subgroup([(2,0)]),subgroup([Y]),subgroup([add((2,0),Y)]),subgroup([X,Y]),{(0,0)}]
# remove duplicate Hs preserving order
Hs=list(dict.fromkeys([tuple(sorted(h)) for h in Hs]));Hs=[set(h) for h in Hs]
print('subgroups',[(len(h),sorted(h)) for h in Hs])
I=(tuple(range(8)),tuple([1]*8)) # not used

def comp(A,B):
 pa,sa=A;pb,sb=B;n=len(pb)
 return (tuple(pa[pb[q]] for q in range(n)),tuple(sa[pb[q]]*sb[q] for q in range(n)))
def ident(n):return (tuple(range(n)),tuple([1]*n))
def power(A,k):
 R=ident(len(A[0]))
 for _ in range(k):R=comp(A,R)
 return R
def trace(A):
 p,s=A;return sum(s[q] for q in range(len(p)) if p[q]==q)
def fixed_dim(A,order):
 return sum(trace(power(A,k)) for k in range(order))//order

def cycles_fixed(A):
 p,s=A;n=len(p);seen=[False]*n;r=0
 for i in range(n):
  if seen[i]:continue
  prod=1;q=i
  while not seen[q]:
   seen[q]=True;prod*=s[q];q=p[q]
  if prod==1:r+=1
 return r

def enum_orbit(H):
 # cosets of H
 cosets=[];seen=set()
 for g in G:
  if g in seen:continue
  c=tuple(sorted(add(g,h) for h in H));cosets.append(c);seen.update(c)
 ci={g:q for q,c in enumerate(cosets) for g in c};n=len(cosets)
 px=tuple(ci[add(X,g)] for g in cosets for _ in [0]) if False else tuple(ci[add(X,c[0])] for c in cosets)
 py=tuple(ci[add(Y,c[0])] for c in cosets for _ in [0]) if False else tuple(ci[add(Y,c[0])] for c in cosets)
 types=[]
 for bx in itertools.product((1,-1),repeat=n):
  A=(px,bx)
  if power(A,4)!=ident(n):continue
  for by in itertools.product((1,-1),repeat=n):
   B=(py,by)
   if power(B,2)!=ident(n):continue
   if comp(A,B)!=comp(B,A):continue
   # all group matrices
   mats={(0,0):ident(n),X:A,Y:B}
   for a in range(4):
    for b in range(2):
     if (a,b) not in mats:mats[(a,b)]=comp(power(A,a),power(B,b))
   # fixed subgroup dimensions
   def fd(gen,order):
    M=mats[gen];return sum(trace(power(M,k)) for k in range(order))//order
   rg=sum(trace(M) for M in mats.values())//8
   sig=(rg,fd(X,4),fd(add(X,Y),4),fd((2,0),2),fd(Y,2),fd(add((2,0),Y),2))
   # sanity cycle fixed
   assert fd(X,4)==cycles_fixed(A) and fd(Y,2)==cycles_fixed(B)
   px_parity=sum(s<0 for s in bx)%2;py_parity=sum(s<0 for s in by)%2
   types.append({'n':n,'H':sorted(H),'px':px,'sx':bx,'py':py,'sy':by,'sig':sig,'par':(px_parity,py_parity),'mats':mats})
 return types
alltypes=[]
for H in Hs:
 ts=enum_orbit(H);alltypes.extend(ts)
 print('H size',len(H),'n',8//len(H),'types',len(ts),'signatures',len(set(t['sig'] for t in ts)),'parities',collections.Counter(t['par'] for t in ts))
print('total',len(alltypes))
print('sample n8',sum(t['n']==8 for t in alltypes))
# Dynamic programming over coordinate orbits
target=(0,2,2,8,8,8)
dp={(0,(0,0,0,0,0,0),(0,0)):(1,())}
for total in range(17):
 ndp={}
 for (n,sig,par),(count,path) in dp.items():
  if n!=total:continue
  for ti,t in enumerate(alltypes):
   nn=n+t['n']
   if nn>16:continue
   ns=tuple(sig[k]+t['sig'][k] for k in range(6))
   if any(ns[k]>(target[k] if k>0 else 16) for k in range(6)):continue
   np=((par[0]+t['par'][0])%2,(par[1]+t['par'][1])%2)
   key=(nn,ns,np)
   if key in ndp:ndp[key]=(ndp[key][0]+count,ndp[key][1])
   else:ndp[key]=(count,path+(ti,))
 dp.update(ndp)
 print('total',total,'states',len(dp))
key=(16,target,(0,0))
print('target key present',key in dp,'count/example',dp.get(key))
if key in dp:
 path=dp[key][1]
 print('path types',[(alltypes[i]['n'],alltypes[i]['sig'],alltypes[i]['par'],alltypes[i]['H']) for i in path])
# Ordered (multiset) dynamic programming and explicit mod-2 search
import numpy as np
B0=(0,0,0,0,0,0)
# Recompute counts/examples without duplicate orderings.
dp=[{} for _ in range(17)]
dp[0][(B0,(0,0))]=(1,())
for ti,t in enumerate(alltypes):
 for n in range(17):
  for (sig,par),(count,path) in list(dp[n].items()):
   nn=n+t['n']
   if nn>16:continue
   ns=tuple(sig[k]+t['sig'][k] for k in range(6))
   if any(ns[k]>(target[k] if k>0 else 16) for k in range(6)):continue
   npar=((par[0]+t['par'][0])%2,(par[1]+t['par'][1])%2)
   kk=(ns,npar)
   if kk in dp[nn]:dp[nn][kk]=(dp[nn][kk][0]+count,dp[nn][kk][1])
   else:dp[nn][kk]=(count,path+(ti,))
print('ordered target',dp[16].get((target,(0,0))))
# U basis B and K=2B^{-1}, all computed modulo 8.
N2=np.zeros((16,16),dtype=np.int64)
N2[:,0]=1
for k in range(1,15):N2[k,k]=2;N2[15,k]=2
N2[15,15]=4
K=np.zeros((16,16),dtype=np.int64)
K[0,0]=4
for i in range(1,15):K[i,0]=-2;K[i,i]=2
K[15,0]=13
for j in range(1,15):K[15,j]=-1
K[15,15]=1
N2%=8;K%=8

def monomial_data(path):
 px=[];sx=[];py=[];sy=[];off=0
 for ti in path:
  t=alltypes[ti];n=t['n']
  px.extend(p+off for p in t['px']);sx.extend(t['sx'])
  py.extend(p+off for p in t['py']);sy.extend(t['sy']);off+=n
 assert off==16
 return tuple(px),tuple(sx),tuple(py),tuple(sy)

def induced_mod2(p,s):
 p=np.array(p,dtype=int);s=np.array(s,dtype=np.int64)
 M=np.empty((16,16),dtype=np.int64)
 M[p,:]=N2*s[:,None]
 T=(K@M)%8
 assert np.all((T==0)|(T==4))
 return ((T//4)%2).astype(np.int64)

def joint_dim(C,D):
 rows=[]
 for A in (C,D):
  for r in range(16):
   mask=0
   for c in range(16):
    if int(A[r,c])^(1 if r==c else 0):mask|=1<<c
   rows.append(mask)
 basis={}
 for mask in rows:
  while mask:
   p=mask.bit_length()-1
   if p in basis:mask^=basis[p]
   else:basis[p]=mask;break
 return 16-len(basis)

def evaluate_path(path,verbose=False):
 px,sx,py,sy=monomial_data(path)
 C=induced_mod2(px,sx);D=induced_mod2(py,sy)
 d=joint_dim(C,D)
 if verbose:print('eval',d,path)
 return d,(px,sx,py,sy,C,D)

found=None
# Check the DP example first.
ex=dp[16].get((target,(0,0)))
if ex:
 d,data=evaluate_path(ex[1],True)
 if d<=6:found=(ex[1],d,data)
# Enumerate all integral-signature multisets until a small mod-2 invariant space is found.
if found is None:
 nodes=[0]
 def dfs(start,n,sig,par,path):
  global found
  if found is not None:return
  nodes[0]+=1
  if n==16:
   if sig==target and par==(0,0):
    d,data=evaluate_path(path)
    if d<=6:found=(path,d,data)
   return
  for ti in range(start,len(alltypes)):
   t=alltypes[ti];nn=n+t['n']
   if nn>16:continue
   ns=tuple(sig[k]+t['sig'][k] for k in range(6))
   if any(ns[k]>(target[k] if k>0 else 16) for k in range(6)):continue
   np=((par[0]+t['par'][0])%2,(par[1]+t['par'][1])%2)
   dfs(ti,nn,ns,np,path+(ti,))
   if found is not None:return
 dfs(0,0,B0,(0,0),())
 print('dfs nodes',nodes[0])
if found is None:
 print('NO EXAMPLE FOUND')
 RESULT={'found':False,'ordered_count':dp[16].get((target,(0,0)),(0,None))[0]}
else:
 path,d,data=found
 px,sx,py,sy,C,D=data
 print('FOUND dim',d,'path',path)
 print('px',px);print('sx',sx);print('py',py);print('sy',sy)
 print('C',C.tolist());print('D',D.tolist())
 RESULT={'found':True,'dim':d,'path':path,'px':px,'sx':sx,'py':py,'sy':sy,'C':C.tolist(),'D':D.tolist()}
print('RESULT: '+json.dumps(RESULT))