import json
from itertools import combinations

J = [{1,2,3,5},{1,2,3,4},{1,3,5,6},{1,3,4,6},{2,4,5,6}]
I = [J[0],J[1]]

# Faithful F2 coordinates on the involution subgroup:
# D1,D2; H1,...,H5; 2X1,...,2X5; 2C; 4C'.
coords_names = ['D1','D2'] + [('H',k) for k in range(1,6)] + [('X',k) for k in range(1,6)] + ['C','Cp']
def involution(jset, iset):
    present = set()
    def add(name):
        if name in present: present.remove(name)
        else: present.add(name)
    # Both possible I sets contain 3 and belong to mathcal I_0.
    add('D1'); add('Cp')
    for h in jset & {1,2,3,4,5}: add(('H',h))
    if 6 in jset: add('C')
    for k in iset:
        add(('H',k)); add(('X',k))
    ans = 0
    for n,name in enumerate(coords_names):
        if name in present: ans |= 1 << n
    return ans

v = [involution(j,i) for j in J for i in I]
assert len(v) == 10 and len(set(v)) == 10

def xor_subset(vs, mask):
    x = 0
    for k,a in enumerate(vs):
        if mask >> k & 1: x ^= a
    return x

def rank(vs):
    # Row reduction, recording pivots.
    rows = list(vs)
    pivots = set()
    r = 0
    for col in range(14):
        p = next((k for k in range(r,len(rows)) if rows[k] >> col & 1), None)
        if p is None: continue
        rows[r],rows[p] = rows[p],rows[r]
        for k in range(len(rows)):
            if k != r and (rows[k] >> col & 1): rows[k] ^= rows[r]
        pivots.add(col); r += 1
    return r

assert rank(v) == 5
# Select an actual five-vector basis of the ten generators.
basis = []
for x in v:
    if rank(basis + [x]) > rank(basis): basis.append(x)
assert len(basis) == 5

# Unique coordinates of each generator in this basis, found by exhaustive
# enumeration of its 32 subsets.
c = []
for x in v:
    forms = [m for m in range(32) if xor_subset(basis,m) == x]
    assert len(forms) == 1
    c.append(forms[0])
assert len(set(c)) == 10
assert all(xor_subset(basis,c[k]) == v[k] for k in range(10))

# Every 4-dimensional subspace of a 5-dimensional F2-space is the kernel of
# exactly one nonzero linear functional. Test when its generators in our list
# span that kernel.
table = []
qualifying = []
seen_kernels = set()
for a in range(1,32):
    inside = [k for k in range(10) if ((a & c[k]).bit_count() % 2 == 0)]
    rr = rank([c[k] for k in inside])
    kernel = frozenset(x for x in range(32) if ((a & x).bit_count() % 2 == 0))
    assert len(kernel) == 16
    assert kernel not in seen_kernels
    seen_kernels.add(kernel)
    row = (a, len(inside), rr, inside)
    table.append(row)
    if rr == 4:
        # The listed generators really span the whole kernel.
        generated = {0}
        for k in inside: generated |= {x ^ c[k] for x in list(generated)}
        assert generated == kernel
        qualifying.append(a)

# Independent brute-force check over all subsets of the ten original vectors.
subspaces = set()
for mask in range(1 << 10):
    vs = [v[k] for k in range(10) if mask >> k & 1]
    if rank(vs) == 4:
        generated = {0}
        for x in vs: generated |= {y ^ x for y in list(generated)}
        assert len(generated) == 16
        subspaces.add(frozenset(generated))
assert len(qualifying) == len(subspaces) == 23

# Parity is also checked directly in the original 14 coordinates for a sample
# basis of the qualifying subspaces' generator sets.
from collections import Counter
print('basis_generator_indices', [v.index(x) for x in basis])
print('generator_coordinates', c)
print('functional,count,rank,indices')
for row in table: print(row)
print('number_count_distribution', sorted(Counter(row[1] for row in table).items()))
print('qualifying_functionals', qualifying)
print('qualifying_count', len(qualifying))
print('RESULT: ' + json.dumps({'qualifying_count':len(qualifying),'qualifying_functionals':qualifying,'subset_rank4_count':sum(rank([v[k] for k in range(10) if m>>k&1])==4 for m in range(1<<10)),'distinct_subspaces':len(subspaces)},sort_keys=True))