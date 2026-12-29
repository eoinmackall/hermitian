import json
# Exact finite verification of the dimension computation over GF(2).
N = 24
params = [(1,0),(0,1),(1,1),(1,2),(1,3),(2,1)]
def ix(j,k):
    return 4*(j-1)+(k%4)
Aperm, Cperm = [], []
for j,(alpha,beta) in enumerate(params,1):
    for k in range(4):
        Aperm.append(ix(j,k+alpha))
        Cperm.append(ix(j,k+2*beta))
assert sorted(Aperm) == list(range(N)) and sorted(Cperm) == list(range(N))
assert all(Aperm[Aperm[Aperm[Aperm[i]]]] == i for i in range(N))
assert all(Cperm[Cperm[i]] == i for i in range(N))
assert all(Aperm[Cperm[i]] == Cperm[Aperm[i]] for i in range(N))

def gf2_rref(rows,ncols):
    rows = [r[:] for r in rows]
    pivots = []
    r = 0
    for c in range(ncols):
        p = next((i for i in range(r,len(rows)) if rows[i][c]),None)
        if p is None:
            continue
        rows[r],rows[p] = rows[p],rows[r]
        for i in range(len(rows)):
            if i != r and rows[i][c]:
                rows[i] = [x^y for x,y in zip(rows[i],rows[r])]
        pivots.append(c)
        r += 1
        if r == len(rows):
            break
    return rows[:r],pivots

def gf2_null_basis(rows,ncols):
    rr,pivots = gf2_rref(rows,ncols)
    free = [c for c in range(ncols) if c not in pivots]
    basis = []
    for f in free:
        v = [0]*ncols
        v[f] = 1
        for i,p in enumerate(pivots):
            v[p] = rr[i][f]
        basis.append(v)
    return basis,pivots

# Relation vectors s_j-s_1 in U=F/2F.
relations = []
for j in range(2,7):
    v = [0]*N
    for k in range(4):
        v[ix(j,k)] ^= 1
        v[ix(1,k)] ^= 1
    relations.append(v)
rel_rref,rel_pivots = gf2_rref(relations,N)
assert len(rel_rref) == 5
dim_S = 5
dim_W = N-dim_S
assert dim_W == 19
for v in relations:
    assert all(v[i] == v[Aperm[i]] and v[i] == v[Cperm[i]] for i in range(N))

def reduce_mod_S(v):
    v = v[:]
    for row,p in zip(rel_rref,rel_pivots):
        if v[p]:
            v = [x^y for x,y in zip(v,row)]
    return v
# S is exactly the block-constant vectors with even parity of block values.
for mask in range(64):
    lambdas = [(mask>>j)&1 for j in range(6)]
    v = [0]*N
    for j in range(1,7):
        for k in range(4):
            v[ix(j,k)] = lambdas[j-1]
    in_S = (sum(reduce_mod_S(v)) == 0)
    assert in_S == (sum(lambdas)%2 == 0)

# Blockwise computation of E_j={u:(A_j-1)u,(C_j-1)u are constant}.
p = [1,0,1,0]
q = [0,1,0,1]
b1 = [1,1,0,0]
b2 = [1,0,1,0]
b3 = [1,0,0,1]
expected_basis = {
    1:[p,q], 2:[b1,b2,b3], 3:[p,q],
    4:[p,q], 5:[p,q], 6:[b1,b2,b3]
}
expected_t = {
    1:[1,1], 2:[0,0,0], 3:[1,1],
    4:[1,1], 5:[1,1], 6:[1,0,1]
}
expected_v = {
    1:[0,0], 2:[1,0,1], 3:[0,0],
    4:[0,0], 5:[0,0], 6:[1,0,1]
}
E_dims = []
parity_rows = [[],[]]
for j,(alpha,beta) in enumerate(params,1):
    conditions = []
    # Constancy of the output of shift-by-sigma minus identity.
    for sigma in (alpha,2*beta):
        for k in (1,2,3):
            row = [0]*4
            row[(k-sigma)%4] ^= 1
            row[k] ^= 1
            row[(-sigma)%4] ^= 1
            row[0] ^= 1
            conditions.append(row)
    basis,_ = gf2_null_basis(conditions,4)
    assert basis == expected_basis[j]
    t = [0]*4
    v = [0]*4
    t[(-alpha)%4] ^= 1
    t[0] ^= 1
    v[(-2*beta)%4] ^= 1
    v[0] ^= 1
    evaluate = lambda f,x: sum(a*b for a,b in zip(f,x))%2
    t_values = [evaluate(t,x) for x in basis]
    v_values = [evaluate(v,x) for x in basis]
    assert t_values == expected_t[j]
    assert v_values == expected_v[j]
    E_dims.append(len(basis))
    parity_rows[0] += t_values
    parity_rows[1] += v_values
assert E_dims == [2,3,2,2,2,3]
product_dim = sum(E_dims)
assert product_dim == 14
# The two parity functionals are independent: on the first basis vectors of
# blocks 1 and 2 (product coordinates 0 and 2) they evaluate to
# (1,0) and (0,1), respectively.
assert parity_rows[0][0] == 1 and parity_rows[1][0] == 0
assert parity_rows[0][2] == 0 and parity_rows[1][2] == 1
_,parity_pivots = gf2_rref(parity_rows,product_dim)
parity_rank = len(parity_pivots)
assert parity_rank == 2
preimage_dim = product_dim-parity_rank
assert preimage_dim == 12
quotient_fixed_dim = preimage_dim-dim_S
assert quotient_fixed_dim == 7

# Independent direct check: lift functionals on R/2R to U.  Unknowns are
# 24 phi-coordinates followed by 24 psi-coordinates.  Include vanishing on S
# and all 24 defining identities.
constraints = []
for relation in relations:
    constraints.append(relation+[0]*N)
    constraints.append([0]*N+relation)
for u in range(N):
    row = [0]*(2*N)
    row[Aperm[u]] ^= 1
    row[u] ^= 1
    row[N+Cperm[u]] ^= 1
    row[N+u] ^= 1
    constraints.append(row)
solution_basis,pivot_columns = gf2_null_basis(constraints,2*N)
constraint_rank = len(pivot_columns)
assert constraint_rank == 22
assert len(solution_basis) == 26
assert dim_W+quotient_fixed_dim == 26
# Verify every constructed solution and independence by its free coordinates.
free_columns = [c for c in range(2*N) if c not in pivot_columns]
for n,v in enumerate(solution_basis):
    assert all(sum(a*b for a,b in zip(row,v))%2 == 0 for row in constraints)
    for q,f in enumerate(free_columns):
        assert v[f] == int(n==q)
result = {
    'dim_R_mod_2': dim_W,
    'relation_rank': dim_S,
    'block_E_dimensions': E_dims,
    'product_dimension': product_dim,
    'parity_constraint_rank': parity_rank,
    'fixed_preimage_dimension': preimage_dim,
    'dim_simultaneous_fixed_subspace': quotient_fixed_dim,
    'pair_constraint_rank': constraint_rank,
    'pair_solution_dimension': len(solution_basis)
}
print('RESULT: '+json.dumps(result,sort_keys=True))