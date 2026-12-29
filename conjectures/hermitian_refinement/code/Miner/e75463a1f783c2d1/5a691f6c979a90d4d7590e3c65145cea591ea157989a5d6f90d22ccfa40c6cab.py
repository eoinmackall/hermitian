import json

# Lexicographic order specified in the question: J, then S.
Js = [(1,2,3,4),(1,2,3,5),(1,2,4,5),(1,3,4,5),(2,3,4,5)]
Ss = [set(), {1,2}, {3,4}, {1,2,3,4}]
I0 = {frozenset({1,2,3,4}), frozenset({1,2,3,5})}
pairs = []
rows = []
# Basis: D1,D2,h1,...,h5,x1,...,x5,2C,4C' (14 coordinates).
for J in Js:
    JS = set(J)
    for S in Ss:
        I = JS.symmetric_difference(S)
        pairs.append((J, tuple(sorted(I))))
        v = 0
        if 3 in I:
            v |= 1 << 0       # D1
        # D2 coordinate is always zero.
        for j in S:
            v |= 1 << (2 + (j-1))  # h_j
        for k in I:
            v |= 1 << (7 + (k-1))  # image of 2X_k
        if 6 in J:
            v |= 1 << 12          # image of 2C
        if frozenset(I) in I0:
            v |= 1 << 13          # image of 4C'
        rows.append(v)

assert len(pairs) == 20 and len(rows) == 20
assert len(set(pairs)) == 20

def xor_sum(indices):
    ans = 0
    for i in indices:
        ans ^= rows[i]
    return ans

def rank(indices):
    basis = {}
    for i in indices:
        x = rows[i]
        while x:
            p = x.bit_length() - 1
            if p in basis:
                x ^= basis[p]
            else:
                basis[p] = x
                break
    return len(basis)

relations = [
    [0,1,4,5], [0,2,4,6], [0,3,4,7], [2,3,8,9],
    [0,2,8,10], [1,2,8,11], [2,3,12,13], [1,3,12,14],
    [1,2,12,15], [0,4,8,12,16], [0,2,3,4,8,12,17],
    [0,1,3,4,8,12,18], [0,1,2,4,8,12,19]
]
independent = [0,1,2,3,4,8,12]
assert rank(independent) == 7
assert all(xor_sum(rel) == 0 for rel in relations)
assert rank(range(20)) == 7

# Independently exhaust all 2^20 domain vectors and count the kernel.
kernel_count = 0
for mask in range(1 << 20):
    x = 0
    m = mask
    i = 0
    while m:
        if m & 1:
            x ^= rows[i]
        m >>= 1
        i += 1
    if x == 0:
        kernel_count += 1
assert kernel_count == 8192
assert kernel_count == 1 << (20 - rank(range(20)))

result = {
    "pairs": pairs,
    "row_masks_hex": [hex(x) for x in rows],
    "rank": rank(range(20)),
    "kernel_dimension": 20-rank(range(20)),
    "kernel_count": kernel_count,
    "independent_rows": independent,
    "relations_verified": relations,
}
print("RESULT: " + json.dumps(result, sort_keys=True))