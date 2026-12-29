import json
mods=[2]*7+[4]*6+[8]
n=14

def vec(terms):
    v=[0]*n
    for i,a in terms: v[i]=(v[i]+a)%mods[i]
    return tuple(v)

def X(v):
    out=[0]*n
    for i in list(range(5))+[6,12]: out[i]=v[i]
    out[5]=(out[5]+v[5])%2
    out[6]=(out[6]+v[5])%2
    out[13]=(-v[13])%8
    vs=[vec([(0,1),(6,1)]),vec([(1,1),(6,1)]),vec([(2,1),(6,1),(5,1)]),vec([(3,1)]),vec([(4,1)])]
    for j in range(5):
        idx=7+j
        out[idx]=(out[idx]-v[idx])%4
        for k in range(n):
            if vs[j][k]: out[k]=(out[k]+v[idx]*vs[j][k])%mods[k]
    return tuple(out)

def Y(v):
    out=list(v)
    for j in range(5):
        idx=7+j
        out[idx]=v[idx]%4
        out[j]=(out[j]+v[idx])%2
    out[12]=(-v[12])%4
    return tuple(out)

def add(v,w): return tuple((v[i]+w[i])%mods[i] for i in range(n))
def px(v,a,b):
    for _ in range(a): v=X(v)
    for _ in range(b): v=Y(v)
    return v

def orbit(r): return sorted(set(px(r,a,b) for a in range(4) for b in range(2)))
basis=[vec([(i,1)]) for i in range(n)]
zero=(0,)*n
# Verify the group action relations and linearity on all basis vectors.
for i,b in enumerate(basis):
    m=mods[i]
    # Well-definedness on the relation m*b=0 for each ambient generator.
    assert all((m*X(b)[k])%mods[k]==0 for k in range(n))
    assert all((m*Y(b)[k])%mods[k]==0 for k in range(n))
    # The group-action relations, and hence invertibility of X and Y.
    assert px(b,4,0)==b and px(b,0,2)==b
    assert X(Y(b))==Y(X(b))
# A direct addition-closure computation, truncated as soon as size exceeds 128.
def truncated_subgroup(req):
    gens=[]
    for r in req: gens.extend(orbit(basis[r]))
    gens=sorted(set(gens))
    S={zero}; queue=[zero]; q=0
    while q<len(queue):
        s=queue[q]; q+=1
        for g in gens:
            t=add(s,g)
            if t not in S:
                S.add(t); queue.append(t)
                if len(S)>128:
                    return 129,None
    return len(S),S
admissible=[]
small_orders={}
for mask in range(32):
    for gamma in (0,1):
        for delta in (0,1):
            for eps in (0,1):
                req=[7+i for i in range(5) if mask>>i&1]
                if gamma: req.append(12)
                if delta: req.append(13)
                if eps: req.append(5)
                order,S=truncated_subgroup(req)
                if S is None: continue
                small_orders[(mask,gamma,delta,eps)]=order
                assert all(X(s) in S and Y(s) in S for s in S)
                membership=[basis[i] in S for i in [7,8,9,10,11,12,13,5]]
                expected=[bool(mask>>i&1) for i in range(5)]+[bool(gamma),bool(delta),bool(eps)]
                for i in req:
                    assert basis[i] in S
                if membership==expected:
                    admissible.append((mask,gamma,delta,eps))
assert len(admissible)==36,len(admissible)
rejected=[key for key in small_orders if key not in admissible]
assert len(small_orders)==38
assert len(rejected)==2
print('small closure count',len(small_orders))
print('rejected small closures',rejected)
print('admissible count',len(admissible))
print('admissible',admissible)
print('RESULT: '+json.dumps({'count':len(admissible),'admissible':[[int(v) for v in t] for t in admissible],'rejected_small':[[int(v) for v in t] for t in rejected]},sort_keys=True))