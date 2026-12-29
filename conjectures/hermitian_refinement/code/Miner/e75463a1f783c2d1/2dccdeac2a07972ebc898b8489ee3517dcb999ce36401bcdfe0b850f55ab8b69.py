import itertools, json

# Even subsets of [6], encoded as 6-bit masks.
def parity(x):
    return x.bit_count() & 1

def span(generators):
    # Return the F_2 span by xor closure; this is exact and finite.
    out = {0}
    for g in generators:
        out |= {x ^ g for x in list(out)}
    return frozenset(out)

def dim2(vectors):
    # Dimension over F_2 via a xor basis.
    basis = {}
    for z in vectors:
        while z:
            p = z.bit_length() - 1
            if p in basis:
                z ^= basis[p]
            else:
                basis[p] = z
                break
    return len(basis)

four_subsets = [sum(1 << i for i in c) for c in itertools.combinations(range(6), 4)]
assert len(four_subsets) == 15 and len(set(four_subsets)) == 15

# Every subset of the 15 size-four subsets has been examined.  Distinct spans
# are collected, so duplicate generating subsets do not affect the count.
spans = set()
for n in range(1, 1 << 15):
    gens = [four_subsets[i] for i in range(15) if (n >> i) & 1]
    spans.add(span(gens))

by_dim = {}
for S in spans:
    r = dim2(S)
    assert r == len(S).bit_length() - 1 and len(S) == 1 << r
    N4 = sum(1 for z in S if z.bit_count() == 4)
    by_dim.setdefault(r, []).append((S, N4))

summary = {}
for r in range(1, 5):
    entries = by_dim.get(r, [])
    n4_values = sorted({N4 for _, N4 in entries})
    # For a four-dimensional K with dim rho(K)=r, each rho-fiber has size
    # 2^(4-r), hence this is the exact upper-bound expression to check.
    max_bound = max(N4 * (1 << (4-r)) for _, N4 in entries)
    assert max_bound <= 12
    summary[str(r)] = {
        "number_of_spans": len(entries),
        "N4_values": n4_values,
        "max_N4_times_fiber": max_bound,
    }

# Check the more specific classification and counts stated in the proof.
assert summary["1"]["number_of_spans"] == 15
assert summary["1"]["N4_values"] == [1]
assert summary["2"]["number_of_spans"] == 75
assert summary["2"]["N4_values"] == [2, 3]
assert summary["3"]["number_of_spans"] == 125
assert summary["3"]["N4_values"] == [3, 5]
assert summary["4"]["number_of_spans"] == 31
assert summary["4"]["N4_values"] == [5, 7, 9]
assert len(spans) == sum(len(by_dim[r]) for r in range(1, 6))
assert dim2(four_subsets) == 5

print("RESULT: " + json.dumps({"subsets_of_size4_generators_examined": (1 << 15) - 1, "by_dimension": summary}, sort_keys=True))