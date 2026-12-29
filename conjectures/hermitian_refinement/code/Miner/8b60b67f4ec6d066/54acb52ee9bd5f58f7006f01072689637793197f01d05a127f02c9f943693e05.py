import json
from functools import reduce

# Bit k of a 4-bit vector is the coefficient of x_{j,k}; pairs encode (u,v) as u | (v << 4).
def shift(v, t):
    w = 0
    for k in range(4):
        if (v >> k) & 1:
            w ^= 1 << ((k + t) % 4)
    return w

def pair(u, v):
    return u | (v << 4)

def vector_span(vectors):
    return {reduce(int.__xor__, [vectors[i] for i in range(len(vectors))
                                  if (mask >> i) & 1], 0)
            for mask in range(1 << len(vectors))}

def cocycle_pairs(A, C):
    ans = []
    for u in range(16):
        Na = u
        cur = u
        for _ in range(3):
            cur = A(cur)
            Na ^= cur
        for v in range(16):
            Nc = v ^ C(v)
            commutation = u ^ A(v) ^ v ^ C(u)
            if Na == 0 and Nc == 0 and commutation == 0:
                ans.append(pair(u, v))
    return ans

alphas = [1, 0, 1, 1, 1, 2]
betas = [0, 1, 1, 2, 3, 1]
expected_h_dims = [1, 2, 1, 1, 1, 2]
expected_z_sizes = [16] * 6
expected_b_sizes = [8, 4, 8, 8, 8, 4]
report = []
for j in range(6):
    A = lambda v, t=alphas[j]: shift(v, t)
    C = lambda v, t=(2*betas[j]) % 4: shift(v, t)
    for w in range(16):
        assert A(A(A(A(w)))) == w
        assert C(C(w)) == w
        assert A(C(w)) == C(A(w))
    Z = cocycle_pairs(A, C)
    B = [pair(A(w) ^ w, C(w) ^ w) for w in range(16)]
    Zset, Bset = set(Z), set(B)
    assert len(Zset) == expected_z_sizes[j]
    assert len(Bset) == expected_b_sizes[j]
    assert Bset.issubset(Zset)
    quotient_size = len(Zset) // len(Bset)
    hdim = quotient_size.bit_length() - 1
    assert 1 << hdim == quotient_size
    assert hdim == expected_h_dims[j]
    s = 15
    p = [(1 << r) ^ (1 << ((r + 2) % 4)) for r in range(2)]
    listed = [pair(0, s)] if j in (0, 2, 3, 4) else [pair(p[r], 0) for r in range(2)]
    assert len(listed) == hdim
    assert all(q in Zset for q in listed)
    Lspan = sorted(vector_span(listed))
    assert len(Lspan) == quotient_size
    # Nonzero combinations are not coboundaries: the listed classes are independent.
    for mask in range(1, quotient_size):
        assert Lspan[mask] not in Bset
    # Exactly one listed combination lies in each cocycle coset modulo B.
    for z in Zset:
        matches = [q for q in Lspan if (z ^ q) in Bset]
        assert len(matches) == 1
    report.append({"j": j+1, "dim_Z": 4, "dim_B": len(Bset).bit_length()-1,
                   "dim_H1": hdim, "listed_classes": len(listed)})

result = {"all_assertions_passed": True, "blocks": report,
          "total_dimension_H1": sum(expected_h_dims), "listed_cocycles": 8}
print("RESULT: " + json.dumps(result, sort_keys=True))