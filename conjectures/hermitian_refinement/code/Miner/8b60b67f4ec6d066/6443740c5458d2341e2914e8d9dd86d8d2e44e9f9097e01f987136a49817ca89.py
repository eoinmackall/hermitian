import itertools, json

# Coordinates 0..4: images of H_1,...,H_5;
# coordinates 5..9: images of 2X_1,...,2X_5;
# coordinates 10,11,12,13: images of 2C,4C',D_1,D_2.
def rank(vectors):
    basis = {}
    for x in vectors:
        y = x
        while y:
            p = y.bit_length() - 1
            if p in basis:
                y ^= basis[p]
            else:
                basis[p] = y
                break
    return len(basis)

pairs_by_T = {}
all_t = []
for J in itertools.combinations(range(6), 4):
    Jmask = sum(1 << j for j in J)
    K = Jmask & 31
    for I in range(32):
        # T is the support of v_{J,I} in the basis 2H_1,...,2H_5,4C.
        T = K ^ I
        if Jmask & 32:
            T |= 32
        # Coordinates of t_{J,I} in B[2].
        t = (T & 31) | (I << 5)
        if T & 32:
            t |= 1 << 10
        if I in (15, 23):  # {1,2,3,4}, {1,2,3,5}
            t |= 1 << 11
        if I & 4:          # 3 in I
            t |= 1 << 12
        pairs_by_T.setdefault(T, []).append((Jmask, I, t))
        all_t.append(t)

assert len(all_t) == 480
assert len(set(all_t)) == 480
assert len(pairs_by_T) == 64
for T in range(64):
    assert len(pairs_by_T[T]) == (10 if T & 32 else 5)

# Enumerate every 3-dimensional subspace of F_2^6 by its 0/1 support masks.
subspaces = set()
for a, b, c in itertools.combinations(range(1, 64), 3):
    P = frozenset((0, a, b, c, a ^ b, a ^ c, b ^ c, a ^ b ^ c))
    if len(P) == 8:
        subspaces.add(P)
assert len(subspaces) == 1395

checked_candidates = 0
for P in subspaces:
    candidates = set()
    seen_T = set()
    for T in P:
        seen_T.add(T)
        for Jmask, I, t in pairs_by_T[T]:
            # By construction t is t_{J,I}, and T is the support of v_{J,I}.
            candidates.add(t)
    assert seen_T == set(P)
    checked_candidates += len(candidates)

    # Greedily select four original candidate vectors, checking independence
    # exactly at each step.  This directly certifies the required subset.
    chosen = []
    for t in sorted(candidates):
        if rank(chosen + [t]) == len(chosen) + 1:
            chosen.append(t)
            if len(chosen) == 4:
                break
    assert len(chosen) == 4
    assert rank(chosen) == 4

result = {
    "pairs_checked": len(all_t),
    "three_dimensional_subspaces_checked": len(subspaces),
    "subspace_candidate_entries_checked": checked_candidates,
    "all_have_four_independent_candidates": True,
}
print("RESULT: " + json.dumps(result, sort_keys=True))