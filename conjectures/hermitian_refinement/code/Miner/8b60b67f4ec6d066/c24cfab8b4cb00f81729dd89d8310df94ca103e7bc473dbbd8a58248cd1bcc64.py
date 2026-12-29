import itertools, json

# Vectors in F_2^6 are represented by bitmasks: bit k-1 corresponds to e_k.
def add(x, y):
    return x ^ y

def span(generators):
    elements = {0}
    for g in generators:
        elements |= {add(x, g) for x in list(elements)}
    return elements

def mask(indices):
    ans = 0
    for i in indices:
        ans |= 1 << (i - 1)
    return ans

def support(x):
    return tuple(i for i in range(1, 7) if (x >> (i - 1)) & 1)

A = {r: mask([k for k in range(1, 6) if k != r]) for r in range(1, 6)}
P = span([A[4], A[5], mask([3, 6])])

size_four_subsets = list(itertools.combinations(range(1, 7), 4))
subsets_of_5 = [tuple(c) for n in range(6) for c in itertools.combinations(range(1, 6), n)]
claim_J = {tuple(sorted(x)) for x in [(1,2,3,5), (1,2,3,4), (1,2,5,6), (1,2,4,6), (3,4,5,6)]}
claim_I = {(), tuple([1,2,3,5]), tuple([1,2,3,4])}

solutions = set()
for J in size_four_subsets:
    u = mask(J)  # u_J is precisely the indicator vector of J.
    for I in subsets_of_5:
        w = mask(I)
        v = add(u, w)
        if u in P and w in P and v in P and len(I) % 4 == 0:
            solutions.add((J, I))

claimed = {(J, I) for J in claim_J for I in claim_I}
assert len(P) == 8
assert solutions == claimed, (sorted(solutions), sorted(claimed))
assert all((J, I) in solutions for J in claim_J for I in claim_I)

P_rows = sorted((support(x) for x in P), key=lambda s: (len(s), s))
weight4_P = sorted((support(x) for x in P if sum((x >> i) & 1 for i in range(6)) == 4), key=lambda s: s)
Ac_in_P = sorted((c for c in range(1, 6) if A[c] in P))

print("P supports:", P_rows)
print("Weight-4 P supports:", weight4_P)
print("A_c in P for c =", Ac_in_P)
print("Number of solutions:", len(solutions))
print("RESULT: " + json.dumps({"P_support_count": len(P_rows), "solution_count": len(solutions), "Ac_in_P": Ac_in_P, "weight4_P_supports": weight4_P}, sort_keys=True))