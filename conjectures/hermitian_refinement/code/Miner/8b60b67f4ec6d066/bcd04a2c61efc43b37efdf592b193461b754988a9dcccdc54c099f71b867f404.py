import json,itertools
# Encode B[2] in F2^14 with ordered basis
# D1,D2,H1,...,H5,2X1,...,2X5,2C,4C'.
pos={'D1':0,'D2':1,'C':12,'Cp':13}
for i in range(1,6):
    pos[f'H{i}']=1+i
    pos[f'X{i}']=6+i

def element(names):
    ans=0
    for name in names:
        ans ^= 1<<pos[name]
    return ans

Js=[{1,2,3,5},{1,2,3,4},{1,2,5,6},{1,2,4,6},{3,4,5,6}]
Is=[Js[0],Js[1]]
I0set=[{1,2,3,4},{1,2,3,5}]
def t(J,I):
    names=[f'H{j}' for j in sorted(J) if j<=5]
    if 6 in J: names.append('C')       # 2C
    for k in sorted(I):
        names.extend([f'H{k}',f'X{k}']) # H_k+2X_k
    if I in I0set: names.append('Cp')   # 4C'
    if 3 in I: names.append('D1')
    return element(names)

ten=[t(J,I) for J in Js for I in Is]
labels=[f't_{r}{s}' for r in range(5) for s in range(2)]

def rank(xs):
    pivots={}
    for x in xs:
        y=x
        while y:
            p=y.bit_length()-1
            if p in pivots:
                y ^= pivots[p]
            else:
                pivots[p]=y
                break
    return len(pivots)

def closure(xs):
    out={0}
    for x in xs:
        out |= {y^x for y in list(out)}
    return frozenset(out)

assert rank(ten)==5
# Select five actual members of the ten as a basis.
basis=[]; basis_indices=[]
for i,x in enumerate(ten):
    if rank(basis+[x])>rank(basis):
        basis.append(x); basis_indices.append(i)
assert len(basis)==5
# Coordinates by brute-force reconstruction; this avoids any coordinate-map ambiguity.
vcoords=[]
for x in ten:
    found=[]
    for mask in range(32):
        y=0
        for i,b in enumerate(basis):
            if mask>>i&1: y ^= b
        if y==x: found.append(mask)
    assert len(found)==1
    vcoords.append(found[0])
for i,c in enumerate(vcoords):
    if i in basis_indices:
        assert c==1<<basis_indices.index(i)
print('basis indices',basis_indices)
print('coordinates',[(lab,hex(c)) for lab,c in zip(labels,vcoords)])

def dot(a,x):
    return (a&x).bit_count()&1

qualifying=[]; excluded=[]
for a in range(1,32):
    inside=[i for i,c in enumerate(vcoords) if dot(a,c)==0]
    r=rank([vcoords[i] for i in inside])
    if r==4:
        qualifying.append(a)
    else:
        excluded.append((a,r,[labels[i] for i in inside]))
print('qualifying count',len(qualifying))
print('excluded',[(hex(a),r,labs) for a,r,labs in excluded])
assert len(qualifying)==23
assert len(excluded)==8
# Independent check by enumerating every subset of the ten original group elements.
subspaces=set(); rank4_subsets=0
for mask in range(1<<10):
    xs=[ten[i] for i in range(10) if mask>>i&1]
    if rank(xs)==4:
        rank4_subsets+=1
        S=closure(xs)
        assert len(S)==16
        subspaces.add(S)
assert len(subspaces)==23
print('rank4 subsets',rank4_subsets,'distinct subspaces',len(subspaces))
print('RESULT: '+json.dumps({'hyperplanes':31,'qualifying_hyperplanes':len(qualifying),'excluded_functionals':[hex(a) for a,r,_ in excluded],'rank4_subsets':rank4_subsets,'distinct_subspaces':len(subspaces)},sort_keys=True))