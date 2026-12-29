import json,itertools
# Basis of B[2]: D1,D2,H1..H5,U1..U5,V,W, where U_i=2X_i, V=2C, W=4C'.
coords=['D1','D2','H1','H2','H3','H4','H5','U1','U2','U3','U4','U5','V','W']
Js=[{1,2,3,5},{1,2,3,4},{1,2,5,6},{1,2,4,6},{3,4,5,6}]
Is=[Js[0],Js[1]]
Ical0=[{1,2,3,4},{1,2,3,5}]

def toggle(v,i):
    return tuple(1-x if j==i else x for j,x in enumerate(v))

def term(J,I):
    v=(0,)*14
    for j in J & set(range(1,6)):
        v=toggle(v,1+j)                 # H_j
    if 6 in J:
        v=toggle(v,12)                  # V=2C
    for k in I:
        v=toggle(v,1+k)                 # H_k
        v=toggle(v,6+k)                 # U_k=2X_k
    if I in Ical0:
        v=toggle(v,13)                  # W=4C'
    if 3 in I:
        v=toggle(v,0)                   # D1
    return v

def mask(v):
    return sum(x<<i for i,x in enumerate(v))

def rank_ints(ms,width):
    a=list(ms); rank=0; piv=[]
    for c in range(width):
        p=next((i for i in range(rank,len(a)) if ((a[i]>>c)&1)),None)
        if p is None: continue
        a[rank],a[p]=a[p],a[rank]
        for i in range(len(a)):
            if i!=rank and ((a[i]>>c)&1): a[i]^=a[rank]
        piv.append(c); rank+=1
        if rank==len(a): break
    return rank,piv,a[:rank]

flat=[(r,s) for r in range(5) for s in range(2)]
vecs=[mask(term(Js[r],Is[s])) for r,s in flat]
rank,piv,rr=rank_ints(vecs,14)
rels=[[(0,0),(0,1),(1,0),(1,1)],[(2,0),(2,1),(3,0),(3,1)],[(2,0),(2,1),(4,0),(4,1)],[(0,0),(0,1),(4,0),(4,1)],[(0,0),(1,0),(2,0),(3,0)]]
relvec=[]
for rel in rels:
    z=0;m=0
    for p in rel:
        q=flat.index(p);m|=1<<q;z^=vecs[q]
    assert z==0
    relvec.append(m)
assert rank_ints(relvec,10)[0]==5
assert rank==5
# Independently enumerate the whole 2^10-dimensional coefficient space.
kernel=[]
for coefficients in range(1<<10):
    z=0
    for q in range(10):
        if (coefficients>>q)&1: z^=vecs[q]
    if z==0: kernel.append(coefficients)
assert len(kernel)==32
assert all(rank_ints(relvec+[m],10)[0]==5 for m in kernel)
# Check the explicit 5x5 minor used in the written proof: rows q0,q1,q3,q4,q8,
# columns H1,H3,H5,U4,U5.
inds=(0,1,3,4,8); cs=(2,4,6,10,11)
minor=[sum(((vecs[i]>>c)&1)<<j for j,c in enumerate(cs)) for i in inds]
assert minor==[16,12,8,18,17]
assert rank_ints(minor,5)[0]==5
print('rank',rank,'relation rank',rank_ints(relvec,10)[0],'kernel size',len(kernel))
print('minor',minor)
print('RESULT: '+json.dumps({'rank':rank,'relation_rank':rank_ints(relvec,10)[0],'kernel_size':len(kernel),'minor_rank':rank_ints(minor,5)[0],'all_relations_verified':True},sort_keys=True))