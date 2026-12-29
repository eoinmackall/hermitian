import itertools, json

# A vector of F_2^6 is a bit mask; bit i-1 corresponds to e_i.
def span(vectors):
    V = {0}
    for x in vectors:
        if x not in V:
            V |= {v ^ x for v in list(V)}
    return tuple(sorted(V))

def vector(subset):
    return sum(1 << (x-1) for x in subset)

# All 75 admissible pairs (J,I), with their three prescribed vectors.
pairs = []
for J in itertools.combinations(range(1,7), 4):
    JS = frozenset(J)
    J0 = JS & frozenset(range(1,6))
    with_e6 = vector({6}) if 6 in JS else 0
    u = vector(J0) | with_e6
    for I in itertools.combinations(range(1,6), 4):
        IS = frozenset(I)
        w = vector(IS)
        v = vector(J0 ^ IS) | with_e6
        pairs.append((JS, IS, u, w, v))
assert len(pairs) == 75
pair_index = {(JS,IS): i for i,(JS,IS,u,w,v) in enumerate(pairs)}
assert len(pair_index) == 75

# Every 3-dimensional subspace occurs as the span of some basis triple.
subspaces = set()
for triple in itertools.combinations(range(1,64), 3):
    V = span(triple)
    if len(V) == 8:
        subspaces.add(V)
assert len(subspaces) == 1395  # Gaussian binomial {6 \brack 3}_2

# beta(a_p,a_q)=0 exactly when |J_p cap J_q|+|I_p cap I_q| is even.
def compatible_quadruple(ids):
    return all(
        (len(pairs[p][0] & pairs[q][0]) + len(pairs[p][1] & pairs[q][1])) % 2 == 0
        for p,q in itertools.combinations(ids, 2)
    )

actual = set()
candidate_P_count = 0
for P in subspaces:
    V = set(P)
    if not any(x & 32 for x in P):   # discard P contained in W
        continue
    candidate_P_count += 1
    allowed = [i for i,(JS,IS,u,w,v) in enumerate(pairs)
               if u in V and w in V and v in V]
    for ids in itertools.combinations(allowed, 4):
        if compatible_quadruple(ids):
            actual.add((P, ids))

# Construct every asserted conclusion configuration, without using the search above.
def S(c):
    return frozenset(x for x in range(1,6) if x != c)

def C(a,r):
    return frozenset((set(range(1,6)) - {a,r}) | {6})

def D(b,r):
    return frozenset((set(range(1,6)) - {b,r}) | {6})

def ids_of(raw_pairs):
    return tuple(sorted(pair_index[(JS,IS)] for JS,IS in raw_pairs))

expected = set()
expected_P = set()
for r in range(1,6):
    for a,b in itertools.combinations([x for x in range(1,6) if x != r], 2):
        P = span([vector(S(a)), vector(S(b)), vector({r,6})])
        assert len(P) == 8 and any(x & 32 for x in P)
        expected_P.add(P)
        gamma1 = ids_of([(S(a),S(a)), (S(b),S(b)),
                         (C(a,r),S(b)), (D(b,r),S(a))])
        gamma2 = ids_of([(S(b),S(a)), (S(a),S(b)),
                         (C(a,r),S(a)), (D(b,r),S(b))])
        V = set(P)
        for gamma in (gamma1,gamma2):
            assert compatible_quadruple(gamma)
            for i in gamma:
                _,_,u,w,v = pairs[i]
                assert u in V and w in V and v in V
            expected.add((P,gamma))

assert len(expected_P) == 30
assert len(expected) == 60
# This equality checks both directions: every searched solution has one of the
# two asserted forms, and every asserted form occurs and passes all conditions.
assert actual == expected
print("RESULT: " + json.dumps({
    "subspaces": len(subspaces),
    "candidate_P": candidate_P_count,
    "compatible_quadruples": len(actual),
    "expected_quadruples": len(expected),
    "expected_P": len(expected_P)
}, sort_keys=True))