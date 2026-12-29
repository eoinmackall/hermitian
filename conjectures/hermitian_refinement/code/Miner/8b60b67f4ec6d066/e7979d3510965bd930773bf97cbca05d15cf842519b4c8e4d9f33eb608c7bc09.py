import itertools, json

def f(t):
    z, w, u = t
    vals = [
        z[0]+z[1] + w[1]+w[3]+w[5]+w[7] + u[0],
        z[2]+z[3] + w[2]+w[3]+w[6]+w[7] + u[1],
        z[1]+z[3]+z[4] + w[4]+w[5]+w[6]+w[7] + u[2],
        u[3], u[4], 0
    ]
    return tuple(x % 2 for x in vals)

def add(a,b):
    return tuple((x+y)%2 for x,y in zip(a,b))

def tau(t, inverse=False):
    z,w,u=t
    if not inverse:
        zp=(z[1],-z[0],z[3],-z[2],z[5],-z[4])
    else:
        zp=(-z[1],z[0],-z[3],z[2],-z[5],z[4])
    return (zp, tuple(-x for x in w), tuple(-x for x in u))

# p_i and q_j, checked directly against f.
es6=[tuple(1 if k==i else 0 for k in range(6)) for i in range(6)]
es8=[tuple(1 if k==i else 0 for k in range(8)) for i in range(8)]
zero6=(0,)*6; zero8=(0,)*8; zero5=(0,)*5
p=[f((e,zero8,zero5)) for e in es6]
q=[f((zero6,e,zero5)) for e in es8]
assert p == [(1,0,0,0,0,0),(1,0,1,0,0,0),(0,1,0,0,0,0),(0,1,1,0,0,0),(0,0,1,0,0,0),(0,0,0,0,0,0)]
assert q == [(0,0,0,0,0,0),(1,0,0,0,0,0),(0,1,0,0,0,0),(1,1,0,0,0,0),(0,0,1,0,0,0),(1,0,1,0,0,0),(0,1,1,0,0,0),(1,1,1,0,0,0)]
assert len(set(p)) == 6 and len(set(q)) == 8

# Exhaustively check f(tau(t)) = f(t) and the same for tau inverse on all residues
# that can occur modulo 2 from z in D6, w in A7, and arbitrary u.
count=0
for zb in itertools.product((0,1), repeat=6):
    if sum(zb)%2: continue
    for wb in itertools.product((0,1), repeat=8):
        if sum(wb)%2: continue
        for ub in itertools.product((0,1), repeat=5):
            t=(zb,wb,ub)
            assert f(tau(t)) == f(t)
            assert f(tau(t,True)) == f(t)
            count += 1

# Enumerate all norm (-2) vectors using the finite bounds on each component.
def vectors(n, maxsq):
    out=[]
    for x in itertools.product((-1,0,1), repeat=n):
        if sum(xi*xi for xi in x) <= maxsq:
            out.append(x)
    return out
Ss=[s for s in vectors(6,1) if sum(xi*xi for xi in s)<=1]
Zs=[z for z in vectors(6,2) if sum(z)%2==0 and sum(xi*xi for xi in z)<=2]
Ws=[w for w in vectors(8,2) if sum(w)==0 and sum(xi*xi for xi in w)<=2]
Us=[u for u in vectors(5,1) if sum(xi*xi for xi in u)<=1]
zero_s=(0,)*6
images=[]
preimages={}
norm_count=0
for a,b,c,d in [(1,0,0,0),(0,2,0,0),(0,0,2,0),(0,0,0,1)]:
    for s in Ss:
        if sum(xi*xi for xi in s)!=a: continue
        for z in Zs:
            if sum(xi*xi for xi in z)!=b: continue
            for w in Ws:
                if sum(xi*xi for xi in w)!=c: continue
                for u in Us:
                    if sum(xi*xi for xi in u)!=d: continue
                    image=add(tuple(x%2 for x in s), f((z,w,u)))
                    images.append(image)
                    preimages.setdefault(image,[]).append((s,z,w,u))
                    norm_count += 1
V0={tuple(1 if k==i else 0 for k in range(3))+(0,0,0) for i in range(3)}
# Build all seven nonzero vectors with last three coordinates zero.
V0=set()
for bits in itertools.product((0,1), repeat=3):
    if bits != (0,0,0): V0.add(bits+(0,0,0))
R=V0 | {tuple(1 if k==i else 0 for k in range(6)) for i in (3,4,5)}
assert set(images) == R
assert len(R) == 10
assert norm_count == 138
print('RESULT: ' + json.dumps({'residue_cases':count,'norm_vectors':norm_count,'image_count':len(R),'images':sorted(images)}, sort_keys=True))