import itertools
import json

# Vectors in F_2^6 are bit masks. Bits 0,...,4 are e_1,...,e_5;
# bit 5 is e_6. E_0 = span(e_1,...,e_5) is represented by masks 0,...,31.
def span5(gens):
    ans = {0}
    for g in gens:
        ans |= {x ^ g for x in list(ans)}
    return tuple(sorted(ans))

# Every 2-dimensional subspace of E_0 has a basis {x,y}; deduplicate the spans.
quotient_spaces = sorted({
    span5((x, y))
    for x in range(1, 32)
    for y in range(x + 1, 32)
    if x != y
})
assert len(quotient_spaces) == 155
assert len(quotient_spaces) == (31 * 30) // ((2**2 - 1) * (2**2 - 2))

# If Q=P intersect E_0, then P=Q union (e_6+Q). This gives each such P once.
spaces = sorted({
    tuple(sorted(set(Q) | {q ^ 32 for q in Q}))
    for Q in quotient_spaces
})
assert len(spaces) == 155
for P in spaces:
    assert len(P) == 8 and 32 in P
    assert all((a ^ b) in P for a in P for b in P)

# There are binom(6,4)=15 choices of J and binom(5,4)=5 choices of I.
Js = list(itertools.combinations(range(1, 7), 4))
Is = list(itertools.combinations(range(1, 6), 4))
assert len(Js) == 15 and len(Is) == 5

def vector_J_I(J, I):
    S = (set(J).intersection(range(1, 6))).symmetric_difference(I)
    ans = 32 if 6 in J else 0
    for j in S:
        ans ^= 1 << (j - 1)
    return ans

pair_vectors = [(J, I, vector_J_I(J, I)) for J in Js for I in Is]
assert len(pair_vectors) == 75

def N(P):
    members = set(P)
    return sum(v in members for _, _, v in pair_vectors)

N_by_space = {P: N(P) for P in spaces}
distribution = {
    n: sum(1 for P in spaces if N_by_space[P] == n)
    for n in sorted(set(N_by_space.values()))
}
assert distribution == {7: 10, 9: 20, 10: 10, 11: 25, 12: 20, 13: 30, 14: 30, 15: 10}
selected = {P for P in spaces if N_by_space[P] == 14}
assert len(selected) == 30

# The stated representative has Q=span(e_1,e_2+e_3).
rep_q = span5((1, 6))
rep = tuple(sorted(set(rep_q) | {q ^ 32 for q in rep_q}))
assert rep == (0, 1, 6, 7, 32, 33, 38, 39)
assert rep in selected and N_by_space[rep] == 14

# All 120 elements of S_5, with coordinate 6 fixed.
perms = list(itertools.permutations(range(1, 6)))
assert len(perms) == 120

def permute_vector(v, sigma):
    ans = 0
    for j in range(1, 7):
        if (v >> (j - 1)) & 1:
            k = sigma[j - 1] if j <= 5 else 6
            ans |= 1 << (k - 1)
    return ans

def permute_space(P, sigma):
    return tuple(sorted(permute_vector(v, sigma) for v in P))

# Check invariance directly, then compute the representative's entire orbit.
for P in selected:
    for sigma in perms:
        sigma_P = permute_space(P, sigma)
        assert sigma_P in N_by_space
        assert N_by_space[sigma_P] == 14
orbit = {permute_space(rep, sigma) for sigma in perms}
assert len(orbit) == 30
assert orbit == selected
stabilizer_size = sum(permute_space(rep, sigma) == rep for sigma in perms)
assert stabilizer_size == 4

result = {
    "spaces_containing_e6": len(spaces),
    "pairs_per_space": len(pair_vectors),
    "N_distribution": distribution,
    "selected_count": len(selected),
    "representative_N": N_by_space[rep],
    "representative_orbit_size": len(orbit),
    "representative_stabilizer_size": stabilizer_size
}
print("RESULT: " + json.dumps(result, sort_keys=True))