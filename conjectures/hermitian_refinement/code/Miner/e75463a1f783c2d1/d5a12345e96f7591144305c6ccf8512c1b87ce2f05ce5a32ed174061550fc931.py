import itertools, json

# Coordinates used: original D1; H1..H5; 2X1..2X5; 2C; 4C'.
# Original D2 never occurs and is omitted.
def tv(J, I):
    J, I = set(J), set(I)
    z = 0
    if 3 in I:
        z ^= 1 << 0
    for j in range(1, 6):
        if (j in J) ^ (j in I):
            z ^= 1 << j
    for k in range(1, 6):
        if k in I:
            z ^= 1 << (5 + k)
    if 6 in J:
        z ^= 1 << 11
    if I in ({1,2,3,4}, {1,2,3,5}):
        z ^= 1 << 12
    return z

def vc(J, I):
    S = (set(J) & set(range(1,6))) ^ set(I)
    return sum(1 << (j-1) for j in S), int(6 in J)

def rank(rows):
    rows = list(rows)
    rr = 0
    for c in range(13):
        p = next((i for i in range(rr, len(rows)) if (rows[i] >> c) & 1), None)
        if p is None:
            continue
        rows[rr], rows[p] = rows[p], rows[rr]
        for i in range(len(rows)):
            if i != rr and ((rows[i] >> c) & 1):
                rows[i] ^= rows[rr]
        rr += 1
    return rr

def pair_key(p):
    return tuple(sorted(p[0])), tuple(sorted(p[1]))

checked_pairs = 0
checked_relations = 0
for r in range(1, 6):
    M = [m for m in range(1,6) if m != r]
    D = {i: (tuple(sorted(set(range(1,6))-{i})), tuple(sorted(set(range(1,6))-{i}))) for i in range(1,6)}
    E = {m: (tuple(sorted(set(range(1,7))-{m,r})), tuple(sorted(set(range(1,6))-{m}))) for m in M}
    allpairs = [(J,I) for J in itertools.combinations(range(1,7),4)
                for I in itertools.combinations(range(1,6),4)]
    selected = [p for p in allpairs if vc(*p) in {(0,0),(1<<(r-1),0),(0,1),(1<<(r-1),1)}]
    expected = list(D.values()) + [E[m] for m in M]
    assert {pair_key(p) for p in selected} == {pair_key(p) for p in expected}
    assert len(selected) == 9
    selected = expected
    keys = [pair_key(p) for p in selected]
    coords = [tv(*p) for p in selected]
    assert rank(coords) == 5

    T = sum(1 << (5+k) for k in range(1,6))
    H_r = 1 << r
    twoC = 1 << 11
    origD1 = 1 << 0
    for i in range(1,6):
        a = int(i != 3)
        b = int(i in (4,5))
        formula = T ^ (1 << (5+i)) ^ (origD1 if a else 0) ^ (1 << 12 if b else 0)
        assert tv(*D[i]) == formula
    K = H_r ^ twoC
    for m in M:
        a = int(m != 3)
        b = int(m in (4,5))
        formula = K ^ T ^ (1 << (5+m)) ^ (origD1 if a else 0) ^ (1 << 12 if b else 0)
        assert tv(*E[m]) == formula
        assert tv(*E[m]) ^ tv(*D[m]) == K

    claimed = [sum(1 << i for i in range(5))]
    for m,n in itertools.combinations(M,2):
        i = 5 + M.index(m)
        j = 5 + M.index(n)
        claimed.append((1 << (m-1)) ^ (1 << (n-1)) ^ (1 << i) ^ (1 << j))
    for lam in claimed:
        value = 0
        for k in range(9):
            if (lam >> k) & 1:
                value ^= coords[k]
        assert value == 0
        checked_relations += 1

    relations = []
    for mask in range(1 << 9):
        value = 0
        for k in range(9):
            if (mask >> k) & 1:
                value ^= coords[k]
        if value == 0:
            relations.append(mask)
    assert len(relations) == 16

    span = {0}
    for lam in claimed:
        span |= {x ^ lam for x in list(span)}
    assert span == set(relations)
    assert rank(claimed) == 4
    checked_pairs += len(selected)

print(json.dumps({'r_values_checked': 5, 'selected_pairs_checked': checked_pairs,
                  'claimed_relations_checked': checked_relations,
                  'relation_module_size_each': 16, 'claimed_span_matches_each': True},
                 sort_keys=True))
print('RESULT: ' + json.dumps({'ok': True, 'r_values': 5, 'pairs': checked_pairs,
                               'relations_per_r': 7, 'relation_module_dimension': 4}, sort_keys=True))