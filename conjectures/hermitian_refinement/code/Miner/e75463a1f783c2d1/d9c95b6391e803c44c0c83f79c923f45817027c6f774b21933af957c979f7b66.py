import json

c0 = (1,0,1,1,1,0,0,0)
d0 = (0,1,1,0,1,1,0,0)
e0 = (0,0,1,0,1,0,0,1)
w  = (0,0,0,0,0,0,1,1)
vecs = [tuple((i >> k) & 1 for k in range(8)) for i in range(256)]

def dot(a,b):
    return sum(x*y for x,y in zip(a,b)) % 2

def add(a,b):
    return tuple((x+y) % 2 for x,y in zip(a,b))

witnesses = {}
for eps1, eps2 in [(1,0),(0,1),(1,1)]:
    v = add(tuple(eps1*x for x in d0), tuple(eps2*x for x in e0))
    found = None
    for mu in vecs:
        if dot(mu,w) == 0 and dot(mu,v) == 1:
            found = mu
            break
    assert found is not None
    lam = (0,)*8
    assert dot(lam,w) == 0
    assert dot(found,w) == 0
    assert dot(lam,c0) == 0
    assert (dot(lam,e0) + dot(found,w)) % 2 == 0
    assert dot(found,v) == 1
    witnesses[f"{eps1},{eps2}"] = {"v": v, "lambda": lam, "mu": found}

print(json.dumps(witnesses, sort_keys=True))
print("RESULT: " + json.dumps({"status":"all three cases verified", "witnesses":witnesses}, sort_keys=True))