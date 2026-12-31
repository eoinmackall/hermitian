import itertools
import json

# All vectors are elements of V=F_2^24, encoded as 24-bit masks.
def ix(j, k):
    return 4 * (j - 1) + (k % 4)

def vec(terms):
    v = 0
    for j, k in terms:
        v ^= 1 << ix(j, k)
    return v

def sj(j):
    return vec([(j, k) for k in range(4)])

L = [sj(j) ^ sj(1) for j in range(2, 7)]
xiP = vec([(j, k) for j in (1, 3, 4, 5) for k in (1, 3)])
xiQ = vec([(j, k) for j in (2, 3, 5, 6) for k in (1, 3)])
W = L + [xiP, xiQ]

C = vec([(1,1), (3,1), (4,1), (5,1), (6,1), (6,3)])
D = vec([(2,1), (3,1), (4,1), (4,3), (5,3), (6,1)])
E = sj(1) ^ vec([(3,1), (4,1), (4,2), (5,0), (6,1), (6,2)])
G = vec([(2,1), (2,2), (3,1), (3,2), (5,2), (5,3), (6,1), (6,2)])
J = vec([(3,1), (3,2), (5,1), (5,2), (6,1), (6,3)])
alpha_shifts = (1, 0, 1, 1, 1, 2)
beta_shifts = (0, 1, 1, 2, 3, 1)

def shifted(v, shifts, multiplier=1):
    out = 0
    for j in range(1, 7):
        for k in range(4):
            if (v >> ix(j, k)) & 1:
                out ^= 1 << ix(j, k + multiplier * shifts[j-1])
    return out

def rref(rows, ncols):
    """Reduced row echelon form; return (rows, pivot columns)."""
    rows = rows[:]
    pivots = []
    r = 0
    for c in range(ncols):
        p = next((i for i in range(r, len(rows)) if (rows[i] >> c) & 1), None)
        if p is None:
            continue
        rows[r], rows[p] = rows[p], rows[r]
        for i in range(len(rows)):
            if i != r and ((rows[i] >> c) & 1):
                rows[i] ^= rows[r]
        pivots.append(c)
        r += 1
        if r == len(rows):
            break
    return rows, pivots

def rank(rows, ncols):
    return len(rref(rows, ncols)[1])

assert rank(L, 24) == 5
assert rank(W, 24) == 7
assert all(shifted(w, alpha_shifts) == w for w in L)
assert all(shifted(w, beta_shifts, 2) == w for w in L)

# Coordinates on V/W.  Reduce pivot columns using the fully reduced rows of W.
wrows, wpivots = rref(W, 24)
pivot_set = set(wpivots)
free_cols = [c for c in range(24) if c not in pivot_set]
q = len(free_cols)
assert q == 17

def quotient(v):
    for row, c in zip(wrows, wpivots):
        if (v >> c) & 1:
            v ^= row
    assert all(((v >> c) & 1) == 0 for c in wpivots)
    return sum(((v >> c) & 1) << i for i, c in enumerate(free_cols))

assert all(quotient(w) == 0 for w in W)

def solve(A, b, nvars):
    """Solve A*x=b over F2, returning x or None if inconsistent."""
    rows = [A[i] | ((b[i] & 1) << nvars) for i in range(len(A))]
    reduced, pivots = rref(rows, nvars + 1)
    for row in reduced:
        if (row & ((1 << nvars) - 1)) == 0 and ((row >> nvars) & 1):
            return None
    x = [0] * nvars
    for i, c in enumerate(pivots):
        if c < nvars:
            x[c] = (reduced[i] >> nvars) & 1
    xm = sum(bit << i for i, bit in enumerate(x))
    assert all(((row & xm).bit_count() & 1) == (rhs & 1) for row, rhs in zip(A, b))
    return xm

def exists_solution(a_c, gamma, iota, beta_c, iota_p):
    # The 27 unknowns are the 24 coordinates of a representative r in V,
    # followed by s,t,delta.  There are 2q equations in V/W.
    ra = 0
    for bit, v in ((a_c, C), (gamma, E), (iota, J)):
        if bit:
            ra ^= v
    rc = 0
    for bit, v in ((beta_c, D), (gamma, G), (iota_p, J)):
        if bit:
            rc ^= v

    # Columns of the linear part, first for a(r)+r, then for c(r)+r.
    columns = []
    for j in range(1, 7):
        for k in range(4):
            u = 1 << ix(j, k)
            columns.append(quotient(shifted(u, alpha_shifts) ^ u))
    columns += [quotient(C), quotient(E), 0]
    first_columns = columns
    columns = []
    for j in range(1, 7):
        for k in range(4):
            u = 1 << ix(j, k)
            columns.append(quotient(shifted(u, beta_shifts, 2) ^ u))
    columns += [quotient(J), quotient(G), quotient(D)]
    second_columns = columns

    A, b = [], []
    for row in range(q):
        mask = 0
        for col, value in enumerate(first_columns):
            if (value >> row) & 1:
                mask |= 1 << col
        A.append(mask)
        b.append((quotient(ra) >> row) & 1)
    for row in range(q):
        mask = 0
        for col, value in enumerate(second_columns):
            if (value >> row) & 1:
                mask |= 1 << col
        A.append(mask)
        b.append((quotient(rc) >> row) & 1)
    return solve(A, b, 27) is not None

checked = 0
for a_c, gamma, iota, beta_c, iota_p in itertools.product((0, 1), repeat=5):
    actual = exists_solution(a_c, gamma, iota, beta_c, iota_p)
    expected = (iota_p == a_c)
    assert actual == expected, ((a_c, gamma, iota, beta_c, iota_p), actual, expected)
    checked += 1
assert checked == 32
print("RESULT: " + json.dumps({"checked": checked, "all_implications_verified": True}, sort_keys=True))