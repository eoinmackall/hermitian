import json

# Basis of R from Miner/e75463a1f783c2d1/3403ca:
# C_{1,k} for k=0,1,2,3, and C_{j,k} for 2<=j<=6, k=1,2,3.
basis = [(1,k) for k in range(4)] + [(j,k) for j in range(2,7) for k in range(1,4)]
idx = {x:i for i,x in enumerate(basis)}

def mask(terms):
    m = 0
    for x in terms:
        m ^= 1 << idx[x]  # symmetric difference = addition in R/2R
    return m

def support(m):
    return sorted(x for x in basis if (m >> idx[x]) & 1)

# Mod-2 supports of 4X and 4Y (the generators of K/2R).
A = mask([(1,1),(1,3),(3,1),(3,3),(4,1),(4,3),(5,1),(5,3)])
B = mask([(2,1),(2,3),(3,1),(3,3),(5,1),(5,3),(6,1),(6,3)])
# Mod-2 supports of U=(a-1)X, V=(a-1)Y, W=(c-1)X, Z=(c-1)Y.
U = mask([(1,1),(3,1),(4,1),(5,1),(6,1),(6,3)])
V = mask([(3,1),(4,1),(4,2),(5,1),(5,2),(5,3),(6,1),(6,2)])
W = mask([(3,1),(3,2),(5,1),(5,2),(6,1),(6,3)])
Z = mask([(2,1),(2,2),(3,1),(3,2),(5,2),(5,3),(6,1),(6,2)])

K = {0, A, B, A ^ B}
assert len(K) == 4
cases = []
for eps, eta in [(0,0),(1,0),(0,1),(1,1)]:
    u = (U if eps else 0) ^ (V if eta else 0)
    w = (W if eps else 0) ^ (Z if eta else 0)
    case = {"bits":[eps,eta], "u_in_K":u in K, "w_in_K":w in K,
            "u_support":support(u), "w_support":support(w)}
    cases.append(case)
    if (eps,eta) == (0,0):
        assert u == 0 and w == 0 and u in K and w in K
    else:
        assert u not in K and w not in K

result = {"basis_size":len(basis), "K_size":len(K), "cases":cases}
print("RESULT: " + json.dumps(result, sort_keys=True))