import json
from itertools import product

# Coordinates are residue classes modulo the order of each generator.
moduli = {'D1':2, 'D2':2, 'C':8, 'Cp':8}
for i in range(1,6):
    moduli[f'H{i}'] = 4
    moduli[f'X{i}'] = 4
names = list(moduli)

def zero():
    return {n:0 for n in names}

def add(x,y):
    return {n:(x[n]+y[n])%moduli[n] for n in names}

def mul(m,x):
    return {n:(m*x[n])%moduli[n] for n in names}

def gen(n,m=1):
    x=zero(); x[n]=(m%moduli[n]); return x

def sumvec(xs):
    x=zero()
    for y in xs: x=add(x,y)
    return x

def a_naive(J,I):
    xs=[]
    for j in sorted(set(J)&set(range(1,6))): xs.append(gen(f'H{j}'))
    if 6 in J: xs.append(gen('C',2))
    for k in sorted(I):
        xs.append(gen(f'H{k}'))
        xs.append(gen(f'X{k}',2))
    if set(I) in [set({1,2,3,4}),set({1,2,3,5})]: xs.append(gen('Cp',4))
    if 3 in I: xs.append(gen('D1'))
    return sumvec(xs)

# q kills 2H_i and 4C.  These residue reductions are coordinates in B.
def q_normal(x):
    y={}
    for n in names:
        if n.startswith('H'):
            y[n]=x[n]%2
        elif n=='C':
            y[n]=x[n]%4
        else:
            y[n]=x[n]%moduli[n]
    return y

def q_add(x,y):
    z={}
    for n in names:
        if n.startswith('H'): z[n]=(x[n]+y[n])%2
        elif n=='C': z[n]=(x[n]+y[n])%4
        else: z[n]=(x[n]+y[n])%moduli[n]
    return z

def q_mul(m,x):
    z={}
    for n in names:
        if n.startswith('H'): z[n]=(m*x[n])%2
        elif n=='C': z[n]=(m*x[n])%4
        else: z[n]=(m*x[n])%moduli[n]
    return z

def q_zero(x):
    return all(v==0 for v in x.values())

def in_U(x):
    # Direct product description of U=<2H_1,...,2H_5,4C>.
    if x['D1'] or x['D2'] or x['Cp']: return False
    if any(x[f'X{i}'] for i in range(1,6)): return False
    if any(x[f'H{i}']%2 for i in range(1,6)): return False
    if x['C']%4: return False
    return True

def u_to_f2(x):
    assert in_U(x)
    v=[x[f'H{i}']//2%2 for i in range(1,6)]
    v.append(x['C']//4%2)
    return tuple(v)

def f2_add(x,y): return tuple((a+b)%2 for a,b in zip(x,y))
def f2_mul(m,x): return tuple((m*a)%2 for a in x)
A4=(1,1,1,0,1,0) # e1+e2+e3+e5
A5=(1,1,1,1,0,0) # e1+e2+e3+e4
E46=(0,0,0,1,0,1)
Pspan={ (0,0,0,0,0,0) }
for v in [A4,A5,E46]:
    Pspan |= {f2_add(w,v) for w in list(Pspan)}
assert len(Pspan)==8

J_I=[({1,2,3,5},{1,2,3,5}),
     ({1,2,3,4},{1,2,3,5}),
     ({1,2,3,5},{1,2,3,4}),
     ({1,2,3,6},{1,2,3,5})]
a=[a_naive(J,I) for J,I in J_I]
k=[q_normal(x) for x in a]
expected=[
 {'D1':1,'H4':0,'H5':0,'X1':2,'X2':2,'X3':2,'X4':0,'X5':2,'C':0,'Cp':4},
 {'D1':1,'H4':1,'H5':1,'X1':2,'X2':2,'X3':2,'X4':0,'X5':2,'C':0,'Cp':4},
 {'D1':1,'H4':1,'H5':1,'X1':2,'X2':2,'X3':2,'X4':2,'X5':0,'C':0,'Cp':4},
 {'D1':1,'H4':0,'H5':1,'X1':2,'X2':2,'X3':2,'X4':0,'X5':2,'C':2,'Cp':4},
]
# Fill omitted coordinates with zero for comparison.
for n in names:
    for expected_k in expected: expected_k.setdefault(n,0)
assert k==expected, (k,expected)
expected_double=[zero(),sumvec([gen('H4',2),gen('H5',2)]),sumvec([gen('H4',2),gen('H5',2)]),None]
expected_double[3]=sumvec([gen('H5',2),gen('C',4)])
for i in range(4):
    assert mul(2,a[i])==expected_double[i], (i,mul(2,a[i]),expected_double[i])
    assert in_U(mul(2,a[i]))
    uv=u_to_f2(mul(2,a[i]))
    assert uv in Pspan, (i,uv)

# Every nonempty subset sum is nonzero, so the four elements form an F2-basis of K.
subset_sums=[]
for mask in range(1,16):
    s={n:0 for n in names}
    for i in range(4):
        if mask>>i&1: s=q_add(s,k[i])
    assert not q_zero(s), mask
    subset_sums.append(tuple(s[n] for n in names))
assert len(set(subset_sums))==15
assert all(q_zero(q_mul(2,ki)) for ki in k)

# Explicitly check the two P memberships used in the section computation.
v45=f2_add(A4,A5)
v56=f2_add(v45,E46)
assert v45==(0,0,0,1,1,0)
assert v56==(0,0,0,0,1,1)
assert u_to_f2(mul(2,a[1]))==v45
assert u_to_f2(mul(2,a[2]))==v45
assert u_to_f2(mul(2,a[3]))==v56

result={
 'naive_lifts':len(a),
 'distinct_nonzero_subset_sums':len(set(subset_sums)),
 'doubling_in_P':True,
 'P_span_size':len(Pspan),
 'status':'all assertions passed'
}
print('RESULT: '+json.dumps(result,sort_keys=True))