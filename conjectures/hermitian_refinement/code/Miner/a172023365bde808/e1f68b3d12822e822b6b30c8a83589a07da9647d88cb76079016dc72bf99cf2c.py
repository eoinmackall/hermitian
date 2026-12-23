import itertools, json
from collections import Counter

# F2^4
def omega(u,v):
    return (u[0]*v[1] + u[1]*v[0] + u[2]*v[3] + u[3]*v[2]) % 2

def all_two_planes():
    seen=set(); out=[]
    vecs=[tuple((n>>i)&1 for i in range(4)) for n in range(1,16)]
    for a in range(len(vecs)):
        for b in range(a+1,len(vecs)):
            v,w=vecs[a],vecs[b]
            W=frozenset(tuple((r*v[i]^s*w[i]) for i in range(4))
                        for r in (0,1) for s in (0,1))
            if len(W)==4 and W not in seen:
                seen.add(W); out.append(W)
    return sorted(out, key=lambda z: sorted(z))

def perp(W):
    return frozenset(v for v in itertools.product((0,1),repeat=4)
                     if all(omega(v,w)==0 for w in W))

def is_nondeg_plane(W):
    return any(omega(u,v)==1 for u in W for v in W)

def two_W(W):
    return sorted({tuple((2*v[i])%4 for i in range(4)) for v in W})

def canon(p, sub):
    return min(tuple((p[i]+s[i])%4 for i in range(4)) for s in sub)

def make_source_model(W):
    # U = W^perp.  Nondegenerate case only for basis search.
    U=perp(W); sub=two_W(W)
    # basis e1,e2 of U with omega 1
    basis=None
    nz=[v for v in U if any(v)]
    for i in range(len(nz)):
        for j in range(i+1,len(nz)):
            if omega(nz[i],nz[j])==1:
                basis=(nz[i],nz[j]); break
        if basis: break
    assert basis is not None
    e1,e2=basis
    def add_e(a,b):
        c=canon(tuple((a[0][i]+b[0][i])%4 for i in range(4)), sub)
        return (c,(a[1]+b[1])%2,(a[2]+b[2])%2)
    def elem(n1,n2,R,S):
        p=tuple((n1*e1[i]+n2*e2[i])%4 for i in range(4))
        return (canon(p,sub),R%2,S%2)
    def q2(e):
        c,R,S=e; A,B,Ap,Bp=c
        return (-A*B+Ap*Bp-R+S)%4
    # unique coefficient representation check
    elems=[]
    for n1 in range(4):
      for n2 in range(4):
        for R in range(2):
          for S in range(2):
            elems.append(elem(n1,n2,R,S))
    assert len(set(elems))==64
    gens=[elem(1,0,0,0),elem(0,1,0,0),elem(0,0,1,0),elem(0,0,0,1)]
    return sub, elem, add_e, q2, gens, elems

# target group T=(Z/4)^2 x (Z/2)^2, q2(u,v,r,s)=uv-r+s mod 4
def add_t(a,b):
    return ((a[0]+b[0])%4,(a[1]+b[1])%4,(a[2]+b[2])%2,(a[3]+b[3])%2)
def q2_t(a):
    u,v,r,s=a
    return (u*v-r+s)%4
T=[(u,v,r,s) for u in range(4) for v in range(4) for r in range(2) for s in range(2)]
T2=[a for a in T if (2*a[0])%4==0 and (2*a[1])%4==0]
assert len(T)==64 and len(T2)==16

def find_isometry(W):
    sub, elem, add_e, q2, gens, elems = make_source_model(W)
    qs=[q2(g) for g in gens]
    betas=[[ (q2(add_e(gens[i],gens[j]))-qs[i]-qs[j])%4 for j in range(4)]
           for i in range(4)]
    # images: first two order<=4 (any T), last two order<=2 (T2)
    candidates1=[y for y in T if q2_t(y)==qs[0]]
    candidates2=[y for y in T if q2_t(y)==qs[1]]
    candidates3=[z for z in T2 if q2_t(z)==qs[2]]
    candidates4=[z for z in T2 if q2_t(z)==qs[3]]
    def pol_t(a,b): return (q2_t(add_t(a,b))-q2_t(a)-q2_t(b))%4
    found=None
    for y1 in candidates1:
      for y2 in candidates2:
        if pol_t(y1,y2)!=betas[0][1]: continue
        for y3 in candidates3:
          if pol_t(y1,y3)!=betas[0][2] or pol_t(y2,y3)!=betas[1][2]: continue
          for y4 in candidates4:
            imgs=[y1,y2,y3,y4]
            ok=True
            for i in range(4):
              for j in range(i+1,4):
                if pol_t(imgs[i],imgs[j])!=betas[i][j]:
                  ok=False; break
              if not ok: break
            if not ok: continue
            # linear map from coefficient tuple to T
            image_vals=set()
            for n1 in range(4):
              for n2 in range(4):
                for R in range(2):
                  for S in range(2):
                    val=(0,0,0,0)
                    for coeff,img in ((n1,y1),(n2,y2),(R,y3),(S,y4)):
                      for _ in range(coeff): val=add_t(val,img)
                    image_vals.add(val)
            if len(image_vals)!=64: continue
            # verify q preservation on all 64 source elements
            good=True
            for n1 in range(4):
              for n2 in range(4):
                for R in range(2):
                  for S in range(2):
                    src=elem(n1,n2,R,S)
                    val=(0,0,0,0)
                    for coeff,img in ((n1,y1),(n2,y2),(R,y3),(S,y4)):
                      for _ in range(coeff): val=add_t(val,img)
                    if q2_t(val)!=q2(src): good=False; break
                  if not good: break
                if not good: break
              if not good: break
            if good:
              found=imgs; break
          if found: break
        if found: break
      if found: break
    return found

planes=all_two_planes()
assert len(planes)==35
nondeg_count=0; lag_count=0; iso_count=0
for W in planes:
    if is_nondeg_plane(W):
        nondeg_count+=1
        imgs=find_isometry(W)
        assert imgs is not None
        iso_count+=1
    else:
        lag_count+=1
        # In the degenerate case W is totally isotropic dim2, hence W=W^perp.
        assert perp(W)==W
        sub=two_W(W)
        U=perp(W)
        # P_W classes all satisfy 2p in 2W, hence quotient elementary abelian.
        classes=sorted({canon(p,sub) for p in itertools.product(range(4),repeat=4)
                        if tuple(x%2 for x in p) in U})
        assert len(classes)==16
        for c in classes:
            c2=canon(tuple((2*c[i])%4 for i in range(4)),sub)
            assert c2==(0,0,0,0)
        # Target has elements of order 4, so the underlying groups are not isomorphic.
        assert any((2*a[0])%4!=0 or (2*a[1])%4!=0 for a in T)

assert (nondeg_count,lag_count,iso_count)==(20,15,20)
print("RESULT: "+json.dumps({
  "two_planes":len(planes),
  "nondegenerate_planes":nondeg_count,
  "lagrangian_planes":lag_count,
  "nondegenerate_isometric_to_target":iso_count,
  "target_elements":len(T)
}, sort_keys=True))
