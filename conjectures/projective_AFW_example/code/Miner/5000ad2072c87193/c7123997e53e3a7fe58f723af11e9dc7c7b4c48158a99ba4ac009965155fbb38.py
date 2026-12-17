import json
from math import gcd
from functools import reduce

# Gram matrix of Lambda = U^{oplus3} oplus E8(-1)^{oplus2} in the basis
# x1,y1,x2,y2,x3,y3, e1..e16 ; E8(-1) = -(Cartan matrix of E8), direct sum of two copies.
A = [[2,-1,0,0,0,0,0,0],
     [-1,2,-1,0,0,0,0,0],
     [0,-1,2,-1,0,0,0,0],
     [0,0,-1,2,-1,0,0,0],
     [0,0,0,-1,2,-1,0,-1],
     [0,0,0,0,-1,2,-1,0],
     [0,0,0,0,0,-1,2,0],
     [0,0,0,0,-1,0,0,2]]
E8n = [[-A[i][j] for j in range(8)] for i in range(8)]
n = 22
G = [[0]*n for _ in range(n)]
for b in range(3):
    G[2*b][2*b+1] = 1; G[2*b+1][2*b] = 0 + 1
for i in range(8):
    for j in range(8):
        G[6+i][6+j] = E8n[i][j]
        G[14+i][14+j] = E8n[i][j]

def dot(a,b): return sum(a[i]*G[i][j]*b[j] for i in range(n) for j in range(n))
idx = {'x1':0,'y1':1,'x2':2,'y2':3,'x3':4,'y3':5}
def V(**kw):
    v=[0]*n
    for k,c in kw.items(): v[idx[k]]=c
    return v

h = V(x1=2, y1=1)
f = V(y1=8, x2=4, x3=1)
u = V(x2=2, x3=1)
v = V(y2=1)

r = {}
r['h_sq'], r['f_sq'], r['u_sq'], r['v_sq'] = dot(h,h), dot(f,f), dot(u,u), dot(v,v)
r['h_f'], r['u_h'], r['u_f'], r['v_f'], r['v_u'], r['v_h'] = dot(h,f),dot(u,h),dot(u,f),dot(v,f),dot(v,u),dot(v,h)
r['primitive_gcds'] = {'h':reduce(gcd,h),'f':reduce(gcd,f),'u':reduce(gcd,u),'v':reduce(gcd,v)}

# nondegeneracy of <h,f>, and linear independence of h,f,u,v
import itertools
sub = [h,f,u,v]
gram_hf = [[dot(h,h),dot(h,f)],[dot(f,h),dot(f,f)]]
r['gram_h_f'] = gram_hf
r['det_gram_h_f'] = gram_hf[0][0]*gram_hf[1][1]-gram_hf[0][1]*gram_hf[1][0]
# independence: rank of 4x22 integer matrix via Gaussian elimination over QQ
Msub = [row[:] for row in zip(*sub)]  # 22 x 4
def rank_int(M):
    M=[row[:] for row in M]; rows=len(M); cols=len(M[0]); rk=0; r0=0
    for c in range(cols):
        p=None
        for i in range(r0,rows):
            if M[i][c]!=0: p=i;break
        if p is None: continue
        M[r0],M[p]=M[p],M[r0]
        pv=M[r0][c]
        for i in range(rows):
            if i!=r0 and M[i][c]!=0:
                q=M[i][c]
                M[i]=[M[i][j]*pv - M[r0][j]*q for j in range(cols)]
        r0+=1
        if r0==rows: break
    return sum(1 for row in M if any(x!=0 for x in row))
r['rank_h_f_u_v'] = rank_int(Msub)

# membership test v in 2Lambda + Z h : exists t in Z with v - t*h in 2Lambda (all coords even)
def in_2L_plus_Zh(w, hh):
    return any(all((w[i]-t*hh[i])%2==0 for i in range(n)) for t in (0,1))
r['v_in_2L_plus_Zh'] = in_2L_plus_Zh(v,h)
r['v_minus_th_parity'] = [[ (v[i]-t*h[i])%2 for i in range(6)] for t in (0,1)]

r['G_symmetric']=all(G[i][j]==G[j][i] for i in range(n) for j in range(n))
r['G_even']=all(G[i][i]%2==0 for i in range(n))
def det_bareiss(M):
    M=[row[:] for row in M]; n=len(M); sign=1; prev=1
    for k in range(n-1):
        if M[k][k]==0:
            p=None
            for i in range(k+1,n):
                if M[i][k]!=0: p=i;break
            if p is None: return 0
            M[k],M[p]=M[p],M[k]; sign=-sign
        for i in range(k+1,n):
            for j in range(k+1,n):
                M[i][j]=(M[i][j]*M[k][k]-M[i][k]*M[k][j])//prev
        prev=M[k][k]
    return sign*M[n-1][n-1]
r['det_G']=det_bareiss(G)

# ---- assertions: exactly the conditions of the target statement ----
assert r['h_sq']==4
assert r['primitive_gcds']['h']==1
assert r['f_sq']==0
assert r['u_h']==0
assert r['h_f']%16==0
assert r['u_f']%16==0
assert r['v_f']%16==4
assert r['v_u']%4==2
assert r['v_in_2L_plus_Zh']==False
# extra structure (not required)
assert r['primitive_gcds']['f']==1 and r['primitive_gcds']['u']==1
assert r['rank_h_f_u_v']==4
assert r['det_gram_h_f']!=0
assert r['G_symmetric'] and r['G_even'] and abs(r['det_G'])==1

print("vectors:", json.dumps({'h':h,'f':f,'u':u,'v':v}))
print("RESULT: " + json.dumps(r, sort_keys=True))
