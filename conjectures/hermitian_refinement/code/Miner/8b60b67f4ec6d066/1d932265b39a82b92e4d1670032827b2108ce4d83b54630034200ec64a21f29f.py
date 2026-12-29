import json,itertools
alpha=[1,0,1,1,1,2]; beta=[0,1,1,2,3,1]
def add_row(rows,n,terms):
 r=[0]*n
 for i in terms:
  r[i]^=1
 rows.append(r)
def rank_gf2(M,n):
 M=[r[:] for r in M]; q=0
 for col in range(n):
  p=next((i for i in range(q,len(M)) if M[i][col]),None)
  if p is None: continue
  M[q],M[p]=M[p],M[q]
  for i in range(q+1,len(M)):
   if M[i][col]: M[i]=[x^y for x,y in zip(M[i],M[q])]
  q+=1
 return q
# Coordinates use sum_k z_k x_{j,-k}; hence a,z coordinate shift is z_k -> z_{k+alpha}.
block_data=[]
all_rows=[]
for j in range(6):
 rows=[]
 def ix(k,w): return 4*w+(k%4)
 for k in range(4):
  add_row(rows,8,[ix(k,0),ix(k+alpha[j],0),ix(k+2*alpha[j],0),ix(k+3*alpha[j],0)])
  add_row(rows,8,[ix(k,1),ix(k+2*beta[j],1)])
  add_row(rows,8,[ix(k,0),ix(k+alpha[j],1),ix(k,1),ix(k+2*beta[j],0)])
 rank=rank_gf2(rows,8)
 block_data.append({'j':j+1,'rank':rank,'dimension':8-rank})
 for r in rows:
  full=[0]*48
  for i in range(8): full[8*j+i]=r[i]
  all_rows.append(full)
 assert rank==4
 assert 8-rank==4
# Explicit bases in the coordinate convention of the preceding comment.
e=lambda k: tuple(int(i==k) for i in range(4))
def add(a,b):return tuple(x^y for x,y in zip(a,b))
bases={}
# j=1,4: sum(u)=0; v constant
bases[1]=[(add(e(0),e(1)),(0,0,0,0)),(add(e(0),e(2)),(0,0,0,0)),(add(e(0),e(3)),(0,0,0,0)),((0,0,0,0),(1,1,1,1))]
bases[4]=bases[1]
# j=3,5: sum(u)=0, v=(p,q,p,q), u0+u2=v0+v1
bases[3]=[(e(0)^e(2) if False else add(e(0),e(2)),(0,0,0,0)),(add(e(1),e(2)),add(e(1),e(3))),(add(e(2),e(3)),add(e(1),e(3))),((0,0,0,0),(1,1,1,1))]
bases[5]=bases[3]
# j=2,6: both u and v invariant under shift by 2
bases[2]=[(add(e(0),e(2)),(0,0,0,0)),(add(e(1),e(3)),(0,0,0,0)),((0,0,0,0),add(e(0),e(2))),((0,0,0,0),add(e(1),e(3)))]
bases[6]=bases[2]
for j in range(1,7):
 sol=set()
 for coefs in itertools.product([0,1],repeat=4):
  u=(0,0,0,0);v=(0,0,0,0)
  for bit,(bu,bv) in zip(coefs,bases[j]):
   if bit:u=add(u,bu);v=add(v,bv)
  sol.add((u,v))
 assert len(sol)==16
 for u,v in sol:
  a=lambda z,k:z[(k+alpha[j-1])%4]
  c=lambda z,k:z[(k+2*beta[j-1])%4]
  assert all((u[k]+a(u,k)+u[(k+2*alpha[j-1])%4]+u[(k+3*alpha[j-1])%4])%2==0 for k in range(4))
  assert all((v[k]+c(v,k))%2==0 for k in range(4))
  assert all((u[k]+a(v,k)+v[k]+c(u,k))%2==0 for k in range(4))
print(json.dumps(block_data))
print('total rank',rank_gf2(all_rows,48),'total dimension',48-rank_gf2(all_rows,48))
print('RESULT: '+json.dumps({'blocks':block_data,'total_dimension':48-rank_gf2(all_rows,48),'all_explicit_bases_checked':True},sort_keys=True))