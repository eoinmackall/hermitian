import itertools, json

I0 = {frozenset({1,2,3,4}), frozenset({1,2,3,5})}

def coordinate_t(J, I):
    # Coordinates: H_1,...,H_5, 2X_1,...,2X_5, 2C, 4C', D_1.
    J, I = set(J), set(I)
    ans = [int((j in J) != (j in I)) for j in range(1,6)]
    ans += [int(j in I) for j in range(1,6)]
    ans += [int(6 in J), int(frozenset(I) in I0), int(3 in I)]
    return tuple(ans)

def coordinate_v(J, I):
    J, I = set(J), set(I)
    S = (J & set(range(1,6))) ^ I
    return tuple(int(j in S) for j in range(1,6)) + (int(6 in J),)

def f2_row_reduce(vectors):
    pivots = {}
    for vector in vectors:
        x = tuple(vector)
        while any(x):
            p = next(i for i,a in enumerate(x) if a)
            if p in pivots:
                x = tuple(a^b for a,b in zip(x,pivots[p]))
            else:
                pivots[p] = x
                break
    return len(pivots), tuple(sorted(pivots))

summary = {}
for r in range(1,6):
    zero = (0,0,0,0,0,0)
    er_e6 = tuple(int(j == r) for j in range(1,6)) + (1,)
    selected = []
    case_ii = []
    for J in itertools.combinations(range(1,7),4):
        for mask in range(32):
            I = frozenset(i+1 for i in range(5) if (mask >> i) & 1)
            v = coordinate_v(J,I)
            if v in {zero, er_e6}:
                selected.append((J,I))
                if 6 in J:
                    case_ii.append((J,I))
    # The selection has five v=0 pairs and ten v=e_r+e_6 pairs.
    assert len(selected) == 15
    assert len(case_ii) == 10
    assert sum(6 not in J for J,I in selected) == 5
    # Exact F_2 row reduction of all selected vectors, and of the ten with 6 in J.
    full_rank, full_pivots = f2_row_reduce([coordinate_t(J,I) for J,I in selected])
    ii_rank, ii_pivots = f2_row_reduce([coordinate_t(J,I) for J,I in case_ii])
    assert full_rank == 6
    assert ii_rank == 6
    assert ii_pivots == (r-1,5,6,7,8,11)
    summary[str(r)] = {"selected": len(selected), "rank": full_rank,
                       "case_ii_rank": ii_rank, "case_ii_pivots": list(ii_pivots)}

print(json.dumps(summary, sort_keys=True))
print("RESULT: " + json.dumps({"all_r_verified": True, "selected_per_r": 15, "rank_per_r": 6}, sort_keys=True))