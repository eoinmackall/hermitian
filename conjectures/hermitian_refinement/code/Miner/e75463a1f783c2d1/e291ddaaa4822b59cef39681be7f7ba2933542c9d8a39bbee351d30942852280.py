import json
from itertools import combinations

# Coordinates of B: D1,D2,H1..H5,X1..X5,C,C'.
orders = [2,2] + [2]*5 + [4]*5 + [4,8]

def add(x,y):
    return [(a+b)%m for a,b,m in zip(x,y,orders)]

def mul(a,x):
    return [(a*b)%m for b,m in zip(x,orders)]

def gen(i):
    x=[0]*14
    x[i]=1
    return x

D1,D2=gen(0),gen(1)
H=[gen(2+i) for i in range(5)]
X=[gen(7+i) for i in range(5)]
C,Cp=gen(12),gen(13)
S5=set(range(1,6))
I0={frozenset({1,2,3,5}),frozenset({1,2,3,4})}
rows=[]
metadata=[]
for c in range(1,6):
    J=S5-{c}
    for r in range(6):
        for It in combinations(range(1,6),r):
            I=set(It)
            if r%2: continue
            t=[0]*14
            for j in J: t=add(t,H[j-1])
            if 6 in J: t=add(t,mul(2,C))
            for k in I:
                t=add(t,H[k-1])
                t=add(t,mul(2,X[k-1]))
            if frozenset(I) in I0: t=add(t,mul(4,Cp))
            if 3 in I: t=add(t,D1)
            assert add(t,t)==[0]*14
            # D1,D2,H1..H5,2X1..2X5,2C,4C'
            v=[t[0],t[1]]+t[2:7]+[t[7+i]//2 for i in range(5)]+[t[12]//2,t[13]//4]
            assert len(v)==14 and set(v)<={0,1}
            rows.append(v)
            metadata.append((c,tuple(sorted(I))))
assert len(rows)==80
assert len({m for m in metadata})==80

# Check the five coordinate relations directly on every one of the 80 rows.
for v in rows:
    D1c,D2c=v[0],v[1]
    h=v[2:7]
    x=v[7:12]
    Cc,Cpc=v[12],v[13]
    assert D2c==0 and Cc==0
    assert (sum(h)%2)==0
    assert (D1c+x[2])%2==0
    assert (sum(x)%2)==0

# The nine rows specified in the proof.
wanted=[(1,(1,3)),(1,(1,2)),(1,()),(1,(1,4)),(1,(1,5)),(2,()),(4,()),(3,()),(1,(1,2,3,5))]
selected=[rows[metadata.index(w)] for w in wanted]

# Exact GF(2) rank and an RREF certificate for the selected rows.
def rref(mat):
    a=[r[:] for r in mat]
    piv=[]
    rr=0
    for col in range(len(a[0])):
        p=next((i for i in range(rr,len(a)) if a[i][col]),None)
        if p is None: continue
        a[rr],a[p]=a[p],a[rr]
        for i in range(len(a)):
            if i!=rr and a[i][col]:
                a[i]=[x^y for x,y in zip(a[i],a[rr])]
        piv.append(col)
        rr+=1
    return rr,piv,a
rank,piv,red=rref(rows)
srank,spiv,sred=rref(selected)
assert rank==9 and srank==9
# Display compact exact certificates.
result={
 'count_S':len(rows),
 'full_rank':rank,
 'kernel_dimension':len(rows)-rank,
 'selected_wanted':wanted,
 'selected_pivot_columns_zero_based':spiv,
 'selected_rref':sred,
 'selected_rows':selected,
 'full_rref_nonzero_rows':rref(rows)[2][:9],
}
print('RESULT: '+json.dumps(result,sort_keys=True))