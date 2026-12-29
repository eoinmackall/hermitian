import itertools, json

orders = [2,2] + [4]*10 + [8,8]
N = len(orders)
D = [0,1]
H = list(range(2,7))
X = list(range(7,12))
C,Cp = 12,13

def vec(terms):
    a = [0]*N
    for i,c in terms:
        a[i] = (a[i]+c) % orders[i]
    return tuple(a)

def add(a,b):
    return tuple((x+y)%m for x,y,m in zip(a,b,orders))

def neg(a):
    return tuple((-x)%m for x,m in zip(a,orders))

def scale(c,a):
    return tuple((c*x)%m for x,m in zip(a,orders))

def lin(a, images):
    # images is a list of vectors for the coordinate generators
    out = (0,)*N
    for i,c in enumerate(a):
        if c:
            out = add(out, scale(c, images[i]))
    return out

zero = (0,)*N
Hvec = [vec([(i,1)]) for i in H]
Xvec = [vec([(i,1)]) for i in X]
D1,D2 = vec([(D[0],1)]),vec([(D[1],1)])
Cv,Cpv = vec([(C,1)]),vec([(Cp,1)])

ximgs = [zero]*N
ximgs[D[0]] = add(D1, scale(2,Hvec[2]))
ximgs[D[1]] = add(add(D1,D2), scale(2,Hvec[1]))
for i in H: ximgs[i] = vec([(i,1)])
ximgs[C] = Cv
ximgs[Cp] = neg(Cpv)
ximgs[X[0]] = add(add(neg(Xvec[0]),Hvec[0]),D1)
ximgs[X[1]] = add(add(neg(Xvec[1]),scale(2,Hvec[0])),add(neg(Hvec[1]),D1))
ximgs[X[2]] = add(add(neg(Xvec[2]),scale(2,Hvec[0])),add(D1,D2))
for k in [3,4]:
    ximgs[X[k]] = add(neg(Xvec[k]),Hvec[k])

yimgs = [zero]*N
yimgs[D[0]] = D1
yimgs[D[1]] = add(D2,scale(2,Hvec[2]))
for i in H: yimgs[i] = neg(vec([(i,1)]))
for k in range(5): yimgs[X[k]] = add(Xvec[k],neg(Hvec[k]))
yimgs[C] = neg(Cv)
yimgs[Cp] = Cpv

r = [zero]*5
r[0] = add(scale(2,Hvec[2]),scale(4,Cpv))
r[1] = add(scale(2,Hvec[2]),scale(4,Cpv))
r[2] = add(add(scale(2,Hvec[1]),scale(2,Hvec[2])),add(D1,scale(4,Cpv)))
v = [add(add(Hvec[k],neg(scale(2,Xvec[k]))),r[k]) for k in range(5)]

checks = {}
for k in range(5):
    checks[f'xv_{k+1} = -v_{k+1}'] = (lin(v[k],ximgs) == neg(v[k]))
    checks[f'yv_{k+1} = v_{k+1}'] = (lin(v[k],yimgs) == v[k])

# Check x and y commute on every generator (and hence define the same linear map on A).
commute = all(lin(ximgs[i],yimgs) == lin(yimgs[i],ximgs) for i in range(N))

count = 0
bad = []
for J in itertools.combinations(range(1,7),4):
    for I in itertools.combinations(range(1,6),4):
        for eps in itertools.product([-1,1], repeat=4):
            # eps is indexed by the four elements of J, with eps_6 used when 6 in J
            emap = dict(zip(J,eps))
            B = zero
            for j in J:
                if j <= 5:
                    B = add(B,scale(emap[j],Hvec[j-1]))
                else:
                    B = add(B,scale(2*emap[j],Cv))
            for rho in itertools.product([-1,1], repeat=5):
                S = zero
                for k in range(1,6):
                    if k in I:
                        S = add(S,scale(rho[k-1],v[k-1]))
                d = add(B,S)
                # x: rho -> -rho; y: eps -> -eps
                dx = add(B,neg(S))
                dy = add(neg(B),S)
                if lin(d,ximgs) != dx or lin(d,yimgs) != dy:
                    bad.append((J,I,eps,rho))
                count += 1

result = {
    'relation_checks': checks,
    'all_generator_images_commute': commute,
    'tuples_checked': count,
    'bad_tuple_count': len(bad),
}
print(json.dumps(result, sort_keys=True))
assert all(checks.values())
assert commute
assert count == 38400
assert not bad
print('RESULT: ' + json.dumps(result, sort_keys=True))
