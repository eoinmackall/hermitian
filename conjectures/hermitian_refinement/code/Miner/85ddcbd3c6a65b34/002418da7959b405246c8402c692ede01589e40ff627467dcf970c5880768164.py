import json,time
import sympy as sp
from sympy import Matrix,zeros,eye
# Exact lattice setup, independently reconstructed from the statement.
n=16
B=zeros(n,n)
for r in range(n):B[r,0]=sp.Rational(1,2)
for i in range(1,15):B[i,i]=1;B[15,i]=1
B[15,15]=2
C=B.T*B
assert B.det()==1 and C.det()==1
# Reduce the signed coordinate actions to this integral basis, using the
# block definitions in the statement.
def block(A,s,T):
    for i in range(4):
        for j in range(4):A[s+i,s+j]=T[i,j]
def P():
    T=zeros(4,4)
    for a,b in [(0,1),(2,3)]:T[a,b]=1;T[b,a]=1
    return T
def JJ():
    T=zeros(4,4)
    for a,b in [(0,1),(2,3)]:T[b,a]=1;T[a,b]=-1
    return T
X=zeros(n,n);Y=zeros(n,n)
block(X,0,-eye(4));block(Y,0,P())
block(X,4,JJ());block(Y,4,sp.diag(1,1,-1,-1))
block(X,8,P());block(Y,8,-P())
block(X,12,JJ())
T=zeros(4,4)
for a,b in [(0,2),(1,3)]:T[a,b]=1;T[b,a]=1
block(Y,12,T)
assert X**4==eye(n) and Y**2==eye(n) and X*Y==Y*X
Bi=B.inv();XB=sp.simplify(Bi*X*B);YB=sp.simplify(Bi*Y*B)
assert all(z.is_integer for z in XB) and all(z.is_integer for z in YB)
assert XB.T*C*XB==C and YB.T*C*YB==C
Xrows=[[int(z)%2 for z in row] for row in XB.tolist()]
Yrows=[[int(z)%2 for z in row] for row in YB.tolist()]
# Column images of basis vectors, as bit masks.
def columns(rows):return [sum(rows[i][j]<<i for i in range(16)) for j in range(16)]
XI=columns(Xrows);YI=columns(Yrows)
def act(w,ims):
    a=0
    while w:
        l=w&-w;j=l.bit_length()-1;a^=ims[j];w-=l
    return a
# Exact RREF bases over F2, using highest set bit as pivot.
def canon(vectors):
    b={}
    for w0 in vectors:
        w=w0
        for p in sorted(b,reverse=True):
            if (w>>p)&1:w^=b[p]
        if w:
            p=w.bit_length()-1
            assert p not in b
            for q in list(b):
                if (b[q]>>p)&1:b[q]^=w
            b[p]=w
    return tuple(b[p] for p in sorted(b,reverse=True))
def reduce_mod(w,DB):
    for x in DB:
        p=x.bit_length()-1
        if (w>>p)&1:w^=x
    return w
def contains(DB,w):return reduce_mod(w,DB)==0
def enumspan(DB):
    out=[0]
    for w in DB:out += [z^w for z in list(out)]
    return out
def null_rows(rows,n=16):
    A=[[(r>>c)&1 for c in range(n)] for r in rows]
    piv=[];r=0
    for c in range(n):
        p=next((i for i in range(r,len(A)) if A[i][c]),None)
        if p is None:continue
        A[r],A[p]=A[p],A[r]
        for i in range(len(A)):
            if i!=r and A[i][c]:A[i]=[a^b for a,b in zip(A[i],A[r])]
        piv.append(c);r+=1
        if r==len(A):break
    free=[c for c in range(n) if c not in piv];out=[]
    for f in free:
        w=[0]*n;w[f]=1
        for i,c in enumerate(piv):w[c]=A[i][f]
        out.append(sum(bit<<i for i,bit in enumerate(w)))
    return out
# Fixed space F=V^G.
FX=[];FY=[]
for i in range(16):
    FX.append(sum((((Xrows[i][j])^(1 if i==j else 0))<<j) for j in range(16)))
    FY.append(sum((((Yrows[i][j])^(1 if i==j else 0))<<j) for j in range(16)))
FB=null_rows(FX+FY)
F=canon(FB);FE=enumspan(F)
assert len(F)==6
for w in FE:assert act(w,XI)==w and act(w,YI)==w
# Gram matrix modulo 2 and induced bilinear form.
GIM=[sum((int(C[i,j])&1)<<i for i in range(16)) for j in range(16)]
gramcache=[0]*(1<<16)
for w in range(1,1<<16):
    l=w&-w;j=l.bit_length()-1;gramcache[w]=gramcache[w-l]^GIM[j]
def perp(DB):return canon(null_rows([gramcache[d] for d in DB]))
# Induced action on V/S and its fixed subspace.  The free coordinates of
# an RREF basis give a complement; clearing pivot coordinates gives a
# unique coset representative.
def quotient_fixed_lifts(DB):
    piv=[x.bit_length()-1 for x in DB]
    free=[i for i in range(16) if i not in piv]
    def qcode(w):
        w=reduce_mod(w,DB);q=0
        for j,c in enumerate(free):
            if (w>>c)&1:q|=1<<j
        return q
    def qrows(ims):
        qim=[qcode(act(1<<c,ims)) for c in free];rr=[]
        for i in range(len(free)):
            r=0
            for j in range(len(free)):
                if ((qim[j]>>i)&1)^(1 if i==j else 0):r|=1<<j
            rr.append(r)
        return rr
    fq=null_rows(qrows(XI)+qrows(YI),len(free))
    lifts=[]
    for q in fq:
        w=0
        for j,c in enumerate(free):
            if (q>>j)&1:w|=1<<c
        lifts.append(w)
    return lifts
visited=set();counts={};paircounts={};bad_candidates=[];t0=time.time()
def dfs(DB):
    DB=canon(DB);key=DB
    if key in visited:return
    # Every visited subspace is checked to be G-stable.
    for w in DB:
        assert contains(DB,act(w,XI)) and contains(DB,act(w,YI))
    visited.add(key);d=len(DB);counts[d]=counts.get(d,0)+1
    if d==5:
        P=perp(DB);assert len(P)==11
        PE=enumspan(P);DE=enumspan(DB)
        radical=[w for w in DE if contains(P,w)]
        fixedperp=[w for w in FE if contains(P,w)]
        rd=(len(radical)).bit_length()-1
        fd=(len(fixedperp)).bit_length()-1
        assert len(radical)==1<<rd and len(fixedperp)==1<<fd
        paircounts[(rd,fd)]=paircounts.get((rd,fd),0)+1
        if fd<4:bad_candidates.append(DB)
        return
    lifts=quotient_fixed_lifts(DB)
    assert lifts # a nonzero quotient of a 2-group has a fixed line
    for mask in range(1,1<<len(lifts)):
        w=0
        for j in range(len(lifts)):
            if (mask>>j)&1:w^=lifts[j]
        T=canon(DB+(w,))
        assert len(T)==d+1
        dfs(T)
dfs(())
print('counts',counts)
print('paircounts',paircounts)
print('bad_candidates',bad_candidates[:10],'seconds',time.time()-t0)
# This is a finite exhaustive check: every G-stable 5-dimensional D was
# reached by the invariant-flag recursion.  None has both required dimensions.
assert not bad_candidates
result={'ok':True,'counts':counts,'paircounts':{str(k):v for k,v in sorted(paircounts.items())},'bad_candidates':bad_candidates}
print('RESULT: '+json.dumps(result,sort_keys=True))