import json, itertools
# Final consolidated exact check of the two finite inputs used in (7b),(7d):
G = [(a,b) for a in range(4) for b in range(4)]
def mul(x,y): return ((x[0]+y[0])%4,(x[1]+y[1])%4)
e=(0,0)
assert all(mul(x,e)==x==mul(e,x) for x in G)
assert all(mul(mul(x,y),z)==mul(x,mul(y,z)) for x in G for y in G for z in G)
# simply transitive left translation: unique g with g.b = a ; trivial stabilisers; orbits size 16
assert all(len([g for g in G if mul(g,b)==a])==1 for a in G for b in G)
assert all(len([g for g in G if mul(g,b)==b])==1 for b in G)
assert all(len({mul(g,b) for g in G})==16 for b in G)
# phi_T on idempotent bases of T(x)T -> Map(G,T)=C^{GxG} is a bijection (permutation matrix)
imgs=[]
for a,b in itertools.product(G,G):
    v={g:a for g in G if mul(g,b)==a}
    assert len(v)==1
    g0=next(iter(v)); imgs.append((g0,v[g0]))
assert len(imgs)==256 and len(set(imgs))==256
RESULT=json.dumps({"abelian_order16":True,"simply_transitive":True,
                   "phi_T_permutation_matrix":True,"card":len(G)})
print("RESULT: "+RESULT)
