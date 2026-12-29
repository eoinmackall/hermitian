import itertools, json

# Exact F2 computation. A group element is encoded by its coordinates with
# respect to D1,D2,H1,...,H5,2X1,...,2X5,2C,4C'; all these generators have
# order 2, so addition is bitwise XOR.
coords = ['D1','D2'] + [f'H{i}' for i in range(1,6)] + [f'2X{i}' for i in range(1,6)] + ['2C',"4C'"]
ci = {c:i for i,c in enumerate(coords)}

def setbit(x,c):
    return x ^ (1 << ci[c])

def t(J,I):
    J=set(J); I=set(I)
    x=0
    for j in J:
        if j<=5:
            x=setbit(x,f'H{j}')
    if 6 in J:
        x=setbit(x,'2C')
    for k in I:
        x=setbit(x,f'H{k}')
        x=setbit(x,f'2X{k}')
    if I in ({1,2,3,4},{1,2,3,5}):
        x=setbit(x,"4C'")
    if 3 in I:
        x=setbit(x,'D1')
    return x

def v(J,I):
    A={j for j in J if j<=5}
    sym=A.symmetric_difference(set(I))
    ans=0
    for j in sym:
        ans ^= 1 << (j-1)
    if 6 in J:
        ans ^= 1 << 5
    return ans

P={0, (1<<1)^(1<<2), (1<<0)^(1<<5), (1<<0)^(1<<1)^(1<<2)^(1<<5)}
domain=[]
for J in itertools.combinations(range(1,7),4):
    for I in itertools.combinations(range(1,6),4):
        if v(J,I) in P:
            domain.append((J,I))
domain.sort()
index={pair:i for i,pair in enumerate(domain)}
assert len(domain)==14, domain

# The displayed basis elements.
def J_without(i):
    return tuple(j for j in range(1,6) if j!=i)
def qJ(r,s):
    return tuple(j for j in range(1,7) if j not in (r,s))
R={1,2,3}
def hJ(z):
    # [6] minus (R minus {z}); R is a subset of [5].
    return tuple(j for j in range(1,7) if j not in (R-{z}))

d={i:(J_without(i),J_without(i)) for i in range(1,6)}
p={(r,s):(J_without(r),J_without(s)) for r in range(1,6) for s in range(1,6)}
q={(r,s):(qJ(r,s),J_without(s)) for r in range(1,7) for s in range(1,6) if r!=s}
h={(z):(hJ(z),J_without(z)) for z in R}

relations=[]
relations.append(('sum_d', [d[i] for i in range(1,6)]))
relations.append(('p23+p32+d2+d3', [p[2,3],p[3,2],d[2],d[3]]))
for s in (3,4,5):
    relations.append((f'q12+q1{s}+d2+d{s}', [q[1,2],q[1,s],d[2],d[s]]))
for s in (2,3):
    relations.append((f'h_R1+h_R{s}+d1+d{s}', [h[1],h[s],d[1],d[s]]))
relations.append(('p23+q13+h_R1+d1', [p[2,3],q[1,3],h[1],d[1]]))
assert len(relations)==8

# Coefficient vectors and their images under the group-valued map.
def coeff(pairs):
    x=0
    for pair in pairs:
        assert pair in index, pair
        x ^= 1 << index[pair]
    return x
rel_coeff=[coeff(pairs) for _,pairs in relations]
rel_images=[coeff([pair for pair in domain if False]) for _ in []] # unused
# Compute the image of a coefficient vector by XORing the t-values of its support.
images={pair:t(*pair) for pair in domain}
def image_of_coeff(x):
    y=0
    while x:
        bit=x & -x
        i=bit.bit_length()-1
        y ^= images[domain[i]]
        x ^= bit
    return y
for (name,pairs),c in zip(relations,rel_coeff):
    assert image_of_coeff(c)==0, (name, image_of_coeff(c))

# Rank and span over F2, using integer bit XOR arithmetic.
def rank(vecs):
    basis={}
    for x in vecs:
        y=x
        while y:
            p=y.bit_length()-1
            if p in basis:
                y ^= basis[p]
            else:
                basis[p]=y
                break
    return len(basis)

def span(vecs):
    out={0}
    for x in vecs:
        out |= {y^x for y in list(out)}
    return out

rel_span=span(rel_coeff)
assert rank(rel_coeff)==8

# Enumerate the entire domain and its kernel, with no numerical linear algebra.
all_coeff=list(range(1<<len(domain)))
images_list=[images[pair] for pair in domain]
def image_all(x):
    y=0
    while x:
        bit=x & -x
        y ^= images_list[bit.bit_length()-1]
        x ^= bit
    return y
kernel={x for x in all_coeff if image_all(x)==0}
map_rank=len(domain) - (len(kernel).bit_length()-1)
assert len(kernel)==256
assert map_rank==6
assert len(rel_span)==256
assert rel_span==kernel

# Also verify each relation by expanding its group coordinates directly.
relation_details=[]
for (name,pairs),c in zip(relations,rel_coeff):
    relation_details.append({'name':name,'pairs':[list(pair) for pair in pairs], 'coefficient_bits':format(c,f'014b')})
result={
    'domain_size':len(domain),
    'domain_pairs':[[list(J),list(I)] for J,I in domain],
    'relation_count':len(relations),
    'relation_rank':rank(rel_coeff),
    'kernel_size':len(kernel),
    'kernel_dimension':len(kernel).bit_length()-1,
    'map_rank':map_rank,
    'relation_span_size':len(rel_span),
    'relation_span_equals_kernel':rel_span==kernel,
    'all_relation_images_zero':True,
    'relations':relation_details,
}
print('RESULT: '+json.dumps(result,sort_keys=True))
