import json
from collections import Counter

# Exact mixed-radix model of A=(Z/4Z)^4 + (Z/8Z)^2.
mods=(4,4,4,4,8,8)
strides=[]
N=1
for m in mods:
    strides.append(N)
    N*=m
assert N==16384

def decode(n):
    return tuple((n//s)%m for s,m in zip(strides,mods))

def encode(x):
    return sum(u*s for u,s in zip(x,strides))

def add(x,y):
    return tuple((u+v)%m for u,v,m in zip(x,y,mods))

def mul(k,x):
    return tuple((k*u)%m for u,m in zip(x,mods))

elems=[decode(n) for n in range(N)]
zero=(0,0,0,0,0,0)
assert encode(zero)==0

# Q=8q (mod 16) and B=16 beta (mod 16), computed with integers.
def Q(x):
    a,b,ap,bp,c,cp=x
    return (-4*a*b-c*c+4*ap*bp+cp*cp)%16

def B(x,y):
    a,b,ap,bp,c,cp=x
    d,e,dp,ep,f,fp=y
    return (-4*(a*e+d*b)-2*c*f+4*(ap*ep+dp*bp)+2*cp*fp)%16

A2=[x for x in elems if mul(2,x)==zero]
assert len(A2)==64
bitvec_of={}
for x in A2:
    v=sum((1<<i) for i,u in enumerate(x) if u)
    assert v not in bitvec_of
    bitvec_of[v]=x
elem_of_bit={v:encode(x) for v,x in bitvec_of.items()}
assert len(bitvec_of)==64
# These are the hypotheses on H; in fact they hold on all of A[2].
for x in A2:
    assert Q(x)==0
    for y in A2:
        assert B(x,y)==0
        assert B(x,y)==(Q(add(x,y))-Q(x)-Q(y))%16

# Identify A[2] with F_2^6. Every 4-space H is W^perp for a unique
# 2-space W for the standard dot product. Enumerate W and deduplicate H.
def dot(u,v):
    return (u&v).bit_count()%2

Hs=set()
for u in range(1,64):
    for v in range(u+1,64):
        W={0,u,v,u^v}
        assert len(W)==4
        H=frozenset(x for x in range(64) if all(dot(x,w)==0 for w in W))
        assert len(H)==16
        Hs.add(H)
assert len(Hs)==651  # Gaussian binomial coefficient [6 choose 4]_2

# For each nonzero h in A[2], store the bitmask of elements orthogonal to h.
orth={}
for h,x in bitvec_of.items():
    if h==0:
        continue
    mask=0
    for n,y in enumerate(elems):
        if B(x,y)==0:
            mask |= 1<<n
    orth[h]=mask

def mask_to_list(mask):
    out=[]
    while mask:
        bit=mask & -mask
        out.append(bit.bit_length()-1)
        mask-=bit
    return out

# (n8,n4,n2) = numbers of cyclic Z/8, Z/4, Z/2 summands.
allowed={
    (2,0,0):'(Z/8)^2',
    (1,1,1):'Z/8 + Z/4 + Z/2',
    (1,0,3):'Z/8 + (Z/2)^3',
    (0,3,0):'(Z/4)^3',
    (0,2,2):'(Z/4)^2 + (Z/2)^2',
    (0,1,4):'Z/4 + (Z/2)^4',
    (0,0,6):'(Z/2)^6',
}
counts=Counter()
signatures={}

for H in Hs:
    Helements={elem_of_bit[h] for h in H}
    # Explicitly check both hypotheses on this H (though true on all A[2]).
    for h in H:
        x=bitvec_of[h]
        assert Q(x)==0
        for k in H:
            assert B(x,bitvec_of[k])==0
    mask=(1<<N)-1
    for h in H:
        if h:
            mask &= orth[h]
    perp=mask_to_list(mask)
    assert len(perp)==1024
    assert Helements.issubset(set(perp))

    # Construct all 64 cosets explicitly and the quotient addition table.
    unseen=set(perp)
    cosets=[]
    elem_to_coset={}
    while unseen:
        n=min(unseen)
        x=elems[n]
        coset={encode(add(x,elems[h])) for h in Helements}
        assert len(coset)==16 and coset.issubset(unseen)
        i=len(cosets)
        cosets.append((n,coset))
        for z in coset:
            elem_to_coset[z]=i
        unseen-=coset
    assert len(cosets)==64 and not unseen
    assert len(elem_to_coset)==1024
    reps=[n for n,_ in cosets]
    table=[]
    for i in reps:
        row=[]
        for j in reps:
            z=encode(add(elems[i],elems[j]))
            row.append(elem_to_coset[z])
        table.append(row)
    identity=elem_to_coset[0]
    # Compute quotient torsion sizes from the actual quotient group operation.
    N2=0
    N4=0
    for i in range(64):
        two=table[i][i]
        four=table[two][two]
        if two==identity:
            N2+=1
        if four==identity:
            N4+=1
    assert N2 in (2,4,8,16,32,64)
    assert N4 in (2,4,8,16,32,64) and N2<=N4<=64

    # If n_j counts invariant factors Z/2^j, then
    # N2=2^(n1+n2+n3), N4=2^(n1+2n2+2n3), and
    # 64=2^(n1+2n2+3n3). Solve these three equations.
    r=N2.bit_length()-1
    t=N4.bit_length()-1
    assert (1<<r)==N2 and (1<<t)==N4
    n3=(6-r)-(t-r)
    n2=(t-r)-n3
    n1=r-n2-n3
    inv=(n3,n2,n1)
    assert n1>=0 and n2>=0 and n3>=0
    assert n1+n2+n3==r and n1+2*n2+3*n3==6
    assert inv in allowed, (sorted(H),inv,N2,N4)
    counts[inv]+=1
    signatures.setdefault(inv,(N2,N4))

assert sum(counts.values())==651
result={
    'number_of_subgroups_checked':len(Hs),
    'results':{
        allowed[k]:{'number_of_H':counts[k],'|C[2]|':signatures[k][0],'|C[4]|':signatures[k][1]}
        for k in sorted(counts)
    }
}
print('RESULT: '+json.dumps(result,sort_keys=True))
