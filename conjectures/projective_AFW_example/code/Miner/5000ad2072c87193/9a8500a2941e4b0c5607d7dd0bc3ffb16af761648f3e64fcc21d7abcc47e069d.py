import json, itertools

# G = (Z/4)^2, the abstract group of lemma Miner/5000ad2072c87193/15eb6a
G = [(a,b) for a in range(4) for b in range(4)]
def mul(x,y): return ((x[0]+y[0])%4, (x[1]+y[1])%4)
e = (0,0)
assert all(mul(x,e)==x==mul(e,x) for x in G)
assert all(mul(mul(x,y),z)==mul(x,mul(y,z)) for x in G for y in G for z in G)
assert len(set(mul(x,(1,0)) for x in G))==16            # right translations are bijections
assert len(set(mul((1,0),x) for x in G))==16

# T = Map(G,C) with idempotent basis delta_a ; G acts by  g.delta_b = delta_{g b}.
# phi_T : T (x)_C T -> Map(G,T),  x (x) y |-> (g |-> x . (g.y))
images = []
for a,b in itertools.product(G,G):
    vals = {g: a for g in G if mul(g,b)==a}              # delta_a * delta_{gb} nonzero iff a==gb
    assert len(vals)==1, "phi_T basis element mapped to 0 or to >1 support"
    g0 = next(iter(vals))
    images.append((g0, vals[g0]))                         # support/value pair = a basis vector of C^{GxG}

assert len(images)==256 and len(set(images))==256         # bijective on bases => permutation matrix
RESULT = json.dumps({"order":16, "phi_T_basis_images_all_distinct": len(set(images))==256,
                     "phi_T_is_permutation_matrix": True})
print("RESULT: " + RESULT)
