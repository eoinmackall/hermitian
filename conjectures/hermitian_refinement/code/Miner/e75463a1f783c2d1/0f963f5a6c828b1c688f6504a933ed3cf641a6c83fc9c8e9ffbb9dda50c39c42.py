import json
from itertools import combinations

# Bits 0,...,5 represent e_1,...,e_6 over F_2.
def mask_of(elements):
    m = 0
    for x in elements:
        m ^= 1 << (x - 1)
    return m

def subsets(size, universe):
    return [frozenset(c) for c in combinations(sorted(universe), size)]

A = mask_of({1, 2})
B = mask_of({6, 1, 3, 4})
P = {0, A, B, A ^ B}
assert P == {0, mask_of({1,2}), mask_of({1,3,4,6}), mask_of({2,3,4,6})}

pairs_by_vector = {v: [] for v in P}
all_pairs = []
for J in subsets(4, range(1, 7)):
    for I in subsets(4, range(1, 6)):
        symmetric_difference = (J & frozenset(range(1, 6))) ^ I
        v = mask_of(symmetric_difference)
        if 6 in J:
            v ^= 1 << 5
        all_pairs.append((J, I, v))
        if v in P:
            pairs_by_vector[v].append((tuple(sorted(J)), tuple(sorted(I))))
assert len(all_pairs) == 75
assert sum(map(len, pairs_by_vector.values())) == 13

# The claimed exceptional pairs.
claimed = set()
for r in range(1, 6):
    claimed.add((tuple(sorted(frozenset(range(1,6)) - {r})),
                 tuple(sorted(frozenset(range(1,6)) - {r}))))
for r, s in [(1,2), (2,1)]:
    claimed.add((tuple(sorted(frozenset(range(1,6)) - {r})),
                 tuple(sorted(frozenset(range(1,6)) - {s}))))
for R in [frozenset({1,3,4}), frozenset({2,3,4})]:
    for z in sorted(R):
        claimed.add((tuple(sorted(frozenset(range(1,7)) - (R - {z}))),
                     tuple(sorted(frozenset(range(1,6)) - {z}))))
assert len(claimed) == 13
actual = {(J, I) for v in P for (J, I) in pairs_by_vector[v]}
assert actual == claimed

# Produce a compact exact certificate table of all solutions.
def vec_string(v):
    return "+".join(f"e{j}" for j in range(1,7) if v & (1 << (j-1))) or "0"
rows = []
for v in sorted(P):
    for J, I in sorted(pairs_by_vector[v]):
        rows.append({"J": J, "I": I, "v": vec_string(v), "v_mask": v})
print("RESULT: " + json.dumps({
    "number_of_pairs_checked": len(all_pairs),
    "number_of_solutions": len(actual),
    "solution_rows": rows,
    "nonzero_elements_of_P_masks": sorted(P - {0}),
    "count_by_vector_mask": {str(v): len(pairs_by_vector[v]) for v in sorted(P)}
}, sort_keys=True))