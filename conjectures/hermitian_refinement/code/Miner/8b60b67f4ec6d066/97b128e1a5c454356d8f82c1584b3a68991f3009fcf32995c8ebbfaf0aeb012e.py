import json

# Vectors in F_2^8 are bit masks: bits 0..3 are u, bits 4..7 are v.
def rref(rank_rows, width=8):
    rows = list(rank_rows)
    pivots = []
    r = 0
    for col in range(width):
        p = next((i for i in range(r, len(rows)) if (rows[i] >> col) & 1), None)
        if p is None:
            continue
        rows[r], rows[p] = rows[p], rows[r]
        for i in range(len(rows)):
            if i != r and ((rows[i] >> col) & 1):
                rows[i] ^= rows[r]
        pivots.append(col)
        r += 1
    return rows[:r], pivots

def rank(rows):
    return len(rref(rows)[1])

def nullspace(equations):
    rows, pivots = rref(equations)
    pivot_set = set(pivots)
    answer = []
    for free in range(8):
        if free in pivot_set:
            continue
        vector = 1 << free
        for row, pivot in zip(rows, pivots):
            if (row >> free) & 1:
                vector |= 1 << pivot
        answer.append(vector)
    return answer

def applies_permutation(vector, permutation):
    image = 0
    for k in range(4):
        if (vector >> k) & 1:
            image ^= 1 << permutation[k]
    return image

def independent_modulo(vectors, coboundaries):
    # Dimension of span(vectors) in span(coboundaries)-quotient, together with
    # the ambient quotient rank, are both obtained by exact row reduction.
    return rank(list(vectors) + coboundaries) - rank(coboundaries)

parameters = [(1,0), (0,1), (1,1), (1,2), (1,3), (2,1)]
report = []
for j, (alpha, beta) in enumerate(parameters, 1):
    A = [(k + alpha) % 4 for k in range(4)]
    C = [(k + 2*beta) % 4 for k in range(4)]

    # A pair (u,v) is a cocycle precisely when N_A(u)=0, (1+C)(v)=0,
    # and (1+C)(u)+(1+A)(v)=0. Construct those 12 equations column by column.
    equations = [0] * 12
    for bit in range(8):
        u = 1 << bit if bit < 4 else 0
        v = 1 << (bit - 4) if bit >= 4 else 0
        norm_u = 0
        term = u
        for _ in range(4):
            norm_u ^= term
            term = applies_permutation(term, A)
        cv = v ^ applies_permutation(v, C)
        commutation = ((u ^ applies_permutation(u, C)) ^
                       (v ^ applies_permutation(v, A)))
        for output_bit in range(4):
            if (norm_u >> output_bit) & 1:
                equations[output_bit] |= 1 << bit
            if (cv >> output_bit) & 1:
                equations[4 + output_bit] |= 1 << bit
            if (commutation >> output_bit) & 1:
                equations[8 + output_bit] |= 1 << bit

    solution_basis = nullspace(equations)
    dim_solution_space = len(solution_basis)
    assert rank(equations) + dim_solution_space == 8

    # The four columns m=x_k give the coboundaries delta(x_k).
    coboundaries = []
    for k in range(4):
        m = 1 << k
        u = m ^ applies_permutation(m, A)
        v = m ^ applies_permutation(m, C)
        coboundaries.append(u | (v << 4))
    dim_coboundaries = rank(coboundaries)
    assert all(rank(solution_basis + [b]) == rank(solution_basis)
               for b in coboundaries)
    dim_h1 = dim_solution_space - dim_coboundaries

    if j in (1, 3, 4, 5):
        listed = [(0b1111 << 4)]                 # (u,v)=(0,s_j)
    else:
        listed = [((1 << r) | (1 << ((r + 2) % 4)))
                  for r in (0, 1)]               # (u,v)=(x_r+x_{r+2},0)

    # Check the listed pairs themselves satisfy all three cocycle equations,
    # are independent modulo coboundaries, and span the full cohomology.
    assert all(rank(solution_basis + [z]) == rank(solution_basis) for z in listed)
    listed_rank_modulo_coboundaries = independent_modulo(listed, coboundaries)
    assert listed_rank_modulo_coboundaries == len(listed)
    assert listed_rank_modulo_coboundaries == dim_h1

    report.append({"j": j, "dim_solution_space": dim_solution_space,
                   "dim_coboundaries": dim_coboundaries,
                   "dim_H1": dim_h1,
                   "listed_rank_modulo_coboundaries": listed_rank_modulo_coboundaries})

assert [entry["dim_H1"] for entry in report] == [1, 2, 1, 1, 1, 2]
assert sum(entry["dim_H1"] for entry in report) == 8
print("RESULT: " + json.dumps({"all_assertions_passed": True,
                               "per_block": report,
                               "total_dim_H1": 8}, sort_keys=True))