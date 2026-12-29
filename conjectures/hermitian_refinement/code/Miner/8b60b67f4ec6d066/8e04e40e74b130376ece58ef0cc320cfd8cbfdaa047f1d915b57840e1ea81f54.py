import itertools, json

# Exhaustive finite check over F_2. In E=F_2^6, bit i-1 represents e_i.
def span(gens):
    out = {0}
    for g in gens:
        out |= {x ^ g for x in list(out)}
    return out

e1e2 = (1 << 0) ^ (1 << 1)
e3e4 = (1 << 2) ^ (1 << 3)
e1e3e5e6 = (1 << 0) ^ (1 << 2) ^ (1 << 4) ^ (1 << 5)
P0 = span([e1e2, e3e4, e1e3e5e6])
assert P0 == {0, 3, 12, 15, 53, 54, 57, 58}

Js = list(itertools.combinations(range(1, 7), 4))
Is = list(itertools.combinations(range(1, 6), 4))
u = lambda J: sum(1 << (j - 1) for j in J)
w = lambda I: sum(1 << (k - 1) for k in I)
validJ = [J for J in Js if u(J) in P0]
validI = [I for I in Is if w(I) in P0]
expected_J = [(1,2,3,4), (1,3,5,6), (1,4,5,6), (2,3,5,6), (2,4,5,6)]
assert validJ == expected_J
assert validI == [(1,2,3,4)]

# Coordinates in the basis D1,D2,H1,...,H5,2X1,...,2X5,2C,4C'.
def t_coords(J, I):
    v = [0] * 14
    for j in set(J) & set(range(1, 6)):
        v[j + 1] ^= 1  # H_j
    if 6 in J:
        v[12] ^= 1     # 2C
    for k in I:
        v[k + 1] ^= 1  # H_k
        v[6 + k] ^= 1  # 2X_k
    if I in [(1,2,3,4), (1,2,3,5)]:
        v[13] ^= 1     # 4C'
    if 3 in I:
        v[0] ^= 1      # D1
    return v

selected = [(J, I, t_coords(J, I)) for J in validJ for I in validI]
expected_rows = [
    [1,0,0,0,0,0,0,1,1,1,1,0,0,1],
    [1,0,0,1,0,1,1,1,1,1,1,0,1,1],
    [1,0,0,1,1,0,1,1,1,1,1,0,1,1],
    [1,0,1,0,0,1,1,1,1,1,1,0,1,1],
    [1,0,1,0,1,0,1,1,1,1,1,0,1,1],
]
assert len(selected) == 5
assert [row for _, _, row in selected] == expected_rows
rows = expected_rows

def gf2_rank(matrix):
    pivots = {}
    for row in matrix:
        x = sum(bit << i for i, bit in enumerate(row))
        while x:
            p = x.bit_length() - 1
            if p in pivots:
                x ^= pivots[p]
            else:
                pivots[p] = x
                break
    return len(pivots)

assert gf2_rank(rows) == 4
assert gf2_rank(rows[:4]) == 4
# The fifth row is the sum of rows 2,3,4 (one-based t1,t2,t3).
assert [rows[1][j] ^ rows[2][j] ^ rows[3][j] for j in range(14)] == rows[4]
# Rows 1..4 remain independent on coordinates H1,H3,2C,4C'.
projection = [[row[j] for j in [2, 4, 12, 13]] for row in rows[:4]]
assert projection == [[0,0,0,1], [0,0,1,1], [0,1,1,1], [1,0,1,1]]
assert gf2_rank(projection) == 4

print('RESULT: ' + json.dumps({'validJ': validJ, 'validI': validI, 'selected_count': len(selected), 'rank': gf2_rank(rows), 'first_four_rank': gf2_rank(rows[:4])}, sort_keys=True))