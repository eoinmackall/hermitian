import json

# Coordinate index x_{j,k} -> 6*(j-1)+k, with k=0,1,2,3.
def x(j,k):
    return 1 << (6*(j-1)+k)

s = []
for j in range(1,7):
    v = 0
    for k in range(4):
        v ^= x(j,k)
    s.append(v)
relations = [s[j-1] ^ s[0] for j in range(2,7)]

def xor_indices(terms):
    v = 0
    for j,k in terms:
        v ^= x(j,k)
    return v

p = xor_indices([(j,k) for j in [1,3,4,5] for k in [1,3]])
q = xor_indices([(j,k) for j in [2,3,5,6] for k in [1,3]])
C = xor_indices([(1,1),(3,1),(4,1),(5,1),(6,1),(6,3)])
D = xor_indices([(2,1),(3,1),(4,1),(4,3),(5,3),(6,1)])
E = s[0] ^ xor_indices([(3,1),(4,1),(4,2),(5,0),(6,1),(6,2)])
G = xor_indices([(2,1),(2,2),(3,1),(3,2),(5,2),(5,3),(6,1),(6,2)])
J = xor_indices([(3,1),(3,2),(5,1),(5,2),(6,1),(6,3)])

# Exact rank over F2 using bitmask Gaussian elimination.
def rank_f2(vectors):
    basis = {}
    for v in vectors:
        while v:
            pivot = v.bit_length()-1
            if pivot in basis:
                v ^= basis[pivot]
            else:
                basis[pivot] = v
                break
    return len(basis)

all_vectors = relations + [p,q,C,D,E,G,J]
r_rel = rank_f2(relations)
r_K = rank_f2(relations+[p,q])
r_L = rank_f2(relations+[C,D,E,G,J])
r_all = rank_f2(all_vectors)
assert r_rel == 5
assert r_K == 7
assert r_L == 10
assert r_all == 12
# The dimensions of p,q and C,D,E,G,J in the quotient are respectively
# 7-5=2 and 10-5=5. Their sum has dimension 12-5=7, hence intersection 0.
result = {
    'relation_rank': r_rel,
    'relation_plus_p_q_rank': r_K,
    'relation_plus_C_D_E_G_J_rank': r_L,
    'all_rank': r_all,
    'quotient_dimension': 24-r_rel,
    'K_dimension': r_K-r_rel,
    'L_dimension': r_L-r_rel,
    'K_plus_L_dimension': r_all-r_rel,
    'intersection_dimension': (r_K-r_rel)+(r_L-r_rel)-(r_all-r_rel)
}
print('RESULT: ' + json.dumps(result, sort_keys=True))