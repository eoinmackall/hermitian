import json
# sanity: confirm the hyperbolic class [M]+[M^vee tensor L] has rank 2 and c1 = ell, for
# the presentation KU^0((P^1)^3) = Z[e1,e2,e3]/(e_i^2), matching 50483e's claims.
BASIS = [tuple(sorted(s)) for s in [] ]
BASIS = []
for mask in range(8):
    BASIS.append(tuple(i+1 for i in range(3) if mask>>i & 1))
BASIS.sort(key=lambda t:(len(t),t))
IDX={b:i for i,b in enumerate(BASIS)}
def one():
    v=[0]*8; v[IDX[()]]=1; return v
def mul(x,y):
    r=[0]*8
    for i,a in enumerate(x):
        if not a: continue
        for j,b in enumerate(y):
            if not b: continue
            s=set(BASIS[i])|set(BASIS[j])
            if len(s)!=len(BASIS[i])+len(BASIS[j]): continue
            r[IDX[tuple(sorted(s))]]+=a*b
    return r
def shift(v,exps):
    # multiply by prod (1+e_k)^{n_k}
    r=v[:]
    for k,n in exps.items():
        t=one(); t[IDX[(k,)]]=n; r=mul(r,t)
    return r
def lb(a,b,c): return shift(one(),{1:a,2:b,3:c})
def k(a,b,c): return [x+y for x,y in zip(lb(a,b,c),lb(2-a,-b,-c))]
checks={}
for t in [(0,1,1),(1,0,0),(3,-2,5),(-1,0,4)]:
    v=k(*t)
    checks[str(t)]={"rank":v[IDX[()]],"c1_coeffs_e123":[v[IDX[(i,)]] for i in (1,2,3)]}
# rank must be 2, and c1 = (2,0,0) = ell for all choices
assert all(d["rank"]==2 for d in checks.values())
assert all(d["c1_coeffs_e123"]==[2,0,0] for d in checks.values())
RESULT=json.dumps({"ok":True,"checks":checks,"ell":[2,0,0]})
print("RESULT: "+RESULT)
