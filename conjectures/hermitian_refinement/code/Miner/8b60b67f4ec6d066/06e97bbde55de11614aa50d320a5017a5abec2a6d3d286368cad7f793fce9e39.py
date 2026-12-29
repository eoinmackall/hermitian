import json,itertools
# Coordinates in B[2]: D1,D2,H1..H5,2X1..2X5,2C,4C'.
coords=['D1','D2']+[f'H{i}' for i in range(1,6)]+[f'2X{i}' for i in range(1,6)]+['2C','4Cp']
pos={name:i for i,name in enumerate(coords)}
calligraphic_I0=[frozenset({1,2,3,4}),frozenset({1,2,3,5})]
def make_t(J,I):
    x=0
    for j in J:
        if j<=5:
            x ^= 1<<pos[f'H{j}']
        elif j==6:
            x ^= 1<<pos['2C']
        else:
            raise ValueError(j)
    for k in I:
        x ^= (1<<pos[f'H{k}']) ^ (1<<pos[f'2X{k}'])
    if I in calligraphic_I0:
        x ^= 1<<pos['4Cp']
    if 3 in I:
        x ^= 1<<pos['D1']
    return x
Js=[frozenset(x) for x in [{2,3,4,5},{1,3,4,5},{2,4,5,6},{1,4,5,6},{1,2,3,6}]]
# The actual I_0 and I_1 in the statement, in that order.
Is=[Js[0],Js[1]]
assert Is==[frozenset({2,3,4,5}),frozenset({1,3,4,5})]
labels=[(r,s) for r in range(5) for s in range(2)]
v=[make_t(J,I) for J in Js for I in Is]
def rank(xs):
    pivots={}
    for y in xs:
        while y:
            p=y.bit_length()-1
            if p in pivots:
                y^=pivots[p]
            else:
                pivots[p]=y
                break
    return len(pivots)
def closure(xs):
    U={0}
    for x in xs:
        U |= {y^x for y in list(U)}
    assert len(U)==2**rank(xs)
    return frozenset(U)
# Select a basis from the ten elements and compute all coordinates by exact search.
bi=[];bv=[]
for i,x in enumerate(v):
    if rank(bv+[x])>rank(bv):
        bi.append(i);bv.append(x)
assert len(bv)==5 and rank(v)==5
assert bi==[0,1,2,4,8]
c=[]
for x in v:
    matches=[]
    for m in range(32):
        y=0
        for j in range(5):
            if (m>>j)&1:
                y^=bv[j]
        if y==x:
            matches.append(m)
    assert len(matches)==1
    c.append(matches[0])
assert c==[1,2,4,7,8,11,13,14,16,19]
assert rank(c)==5
V=closure(v)
assert len(V)==32
# Every hyperplane is the kernel of one nonzero functional a in F_2^5.
def combine_mask(m):
    y=0
    for j in range(5):
        if (m>>j)&1:
            y^=bv[j]
    return y
table=[]
kernel_spans={}
for a in range(1,32):
    contained=[i for i in range(10) if ((a&c[i]).bit_count()%2)==0]
    contained_rank=rank([c[i] for i in contained])
    qualifies=(contained_rank==4)
    table.append({'a':a,'contained':contained,'rank':contained_rank,'qualifies':qualifies})
    if qualifies:
        # Construct the kernel in the original B[2]-coordinates.
        kernel=frozenset(combine_mask(m) for m in range(32) if ((a&m).bit_count()%2)==0)
        assert len(kernel)==16
        kernel_spans[a]=kernel
qual=[row for row in table if row['qualifies']]
nonqual=[row for row in table if not row['qualifies']]
assert len(table)==31 and len(qual)==23 and len(nonqual)==8
assert [row['a'] for row in qual]==[1,2,3,4,5,6,7,8,9,10,11,12,13,14,16,17,18,21,22,25,26,29,30]
assert [(row['a'],row['contained'],row['rank']) for row in nonqual]==[(15,[8,9],2),(19,[2,3,4,5],3),(20,[0,1,4,5],3),(23,[4,5,6,7],3),(24,[0,1,2,3],3),(27,[2,3,6,7],3),(28,[0,1,6,7],3),(31,[],0)]
# Independent check: every spanning subset contains a four-generator basis.
spans=set()
for inds in itertools.combinations(range(10),4):
    if rank([v[i] for i in inds])==4:
        spans.add(closure([v[i] for i in inds]))
assert len(spans)==23
assert spans==set(kernel_spans.values())
# Check the actual vector formulas asserted by the corrected basis calculation.
def vec(**kw):
    x=0
    for name,coeff in kw.items():
        if coeff:
            x ^= 1<<pos[name]
    return x
expected_basis=[
    vec(D1=1,**{'2X2':1,'2X3':1,'2X4':1,'2X5':1}),
    vec(D1=1,H1=1,H2=1,**{'2X1':1,'2X3':1,'2X4':1,'2X5':1}),
    vec(D1=1,H1=1,H2=1,**{'2X2':1,'2X3':1,'2X4':1,'2X5':1}),
    vec(D1=1,H3=1,**{'2X2':1,'2X3':1,'2X4':1,'2X5':1,'2C':1}),
    vec(D1=1,H1=1,H4=1,H5=1,**{'2X2':1,'2X3':1,'2X4':1,'2X5':1,'2C':1})
]
assert bv==expected_basis
print('RESULT: '+json.dumps({'basis_labels':[labels[i] for i in bi],'coordinates':c,'dimension':rank(v),'qualifying_count':len(qual),'qualifying_normals':[row['a'] for row in qual],'nonqualifying':[{'a':row['a'],'contained':row['contained'],'rank':row['rank']} for row in nonqual],'subset_span_count':len(spans),'span_sets_match':spans==set(kernel_spans.values())},sort_keys=True))