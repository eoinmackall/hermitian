import json

N = 24

def bit(j, k):
    return 1 << ((j - 1) * 4 + (k % 4))

def vec(coords):
    z = 0
    for j, k in coords:
        z ^= bit(j, k)
    return z

def row(j):
    return vec([(j, k) for k in range(4)])

def parity(z):
    return z.bit_count() & 1

def shift(v, shifts):
    z = 0
    for j in range(1, 7):
        for k in range(4):
            if (v >> ((j - 1) * 4 + k)) & 1:
                z ^= bit(j, k + shifts[j])
    return z

rels = [row(j) ^ row(1) for j in range(2, 7)]
xiP = vec([(j, k) for j in [1, 3, 4, 5] for k in [1, 3]])
xiQ = vec([(j, k) for j in [2, 3, 5, 6] for k in [1, 3]])
C = vec([(1,1),(3,1),(4,1),(5,1),(6,1),(6,3)])
D = vec([(2,1),(3,1),(4,1),(4,3),(5,3),(6,1)])
E = row(1) ^ vec([(3,1),(4,1),(4,2),(5,0),(6,1),(6,2)])
G = vec([(2,1),(2,2),(3,1),(3,2),(5,2),(5,3),(6,1),(6,2)])
J = vec([(3,1),(3,2),(5,1),(5,2),(6,1),(6,3)])
basis = [C, D, E, G, J]

a_shifts = {1:1, 2:0, 3:1, 4:1, 5:1, 6:2}
c_shifts = {1:0, 2:2, 3:2, 4:0, 5:2, 6:2}

# name, coordinate support, values on (C,D,E,G,J), shift under which invariant
A_funcs = [
    ('L1', row(1),             (1,0,0,0,0), a_shifts),
    ('L2', vec([(2,0),(2,2)]), (0,0,0,1,0), a_shifts),
    ('L3', vec([(2,1),(2,3)]), (0,1,0,1,0), a_shifts),
    ('L4', row(3),             (1,1,1,0,0), a_shifts),
]
B_funcs = [
    ('M1', vec([(1,1),(1,3)]), (1,0,0,0,0), c_shifts),
    ('M2', vec([(4,0),(4,2)]), (0,0,1,0,0), c_shifts),
    ('M3', vec([(2,0),(2,2)]), (0,0,0,1,0), c_shifts),
    ('M4', vec([(2,1),(2,3)]), (0,1,0,1,0), c_shifts),
    ('M5', vec([(3,0),(3,2)]), (0,0,0,1,1), c_shifts),
]

for name, L, expected, shifts in A_funcs + B_funcs:
    # L vanishes on every generator of W = span(rels, xiP, xiQ).
    for w in rels + [xiP, xiQ]:
        assert parity(L & w) == 0, (name, 'W')
    # The tabulated values on C,D,E,G,J.
    assert tuple(parity(L & v) for v in basis) == expected, (name, 'values')
    # L(shift(e_i)) = L(e_i) for every standard basis vector e_i.
    for i in range(N):
        assert parity(L & shift(1 << i, shifts)) == parity(L & (1 << i)), (name, 'invariance', i)

# Exhaustively check the scalar equations obtained by the nine functionals.
# They imply the coefficient relations and the two fixed-vector simplifications
# used in the proof. There are 2^13 choices of all coefficients and s,t,delta.
satisfied = 0
for bits in range(1 << 13):
    cf = [(bits >> i) & 1 for i in range(13)]
    alpha,beta,gamma,eta,iota,alphap,betap,gammap,etap,iotap,s,t,delta = cf
    A_eqs = [
        alpha ^ s,                 # L1
        eta,                       # L2
        beta ^ eta,                # L3
        alpha ^ beta ^ gamma ^ s ^ t,  # L4
    ]
    B_eqs = [
        alphap,                    # M1
        gammap,                    # M2
        etap ^ t,                  # M3
        betap ^ delta ^ etap ^ t,  # M4
        etap ^ t ^ iotap ^ s,      # M5
    ]
    if any(A_eqs) or any(B_eqs):
        continue
    satisfied += 1
    assert beta == 0 and eta == 0
    assert alphap == 0 and gammap == 0
    assert s == alpha and t == gamma
    assert etap == t and delta == betap
    assert iotap == s and iotap == alpha
    ra = 0
    rc = 0
    for cf_i, v in zip(cf[:5], basis):
        if cf_i:
            ra ^= v
    for cf_i, v in zip(cf[5:10], basis):
        if cf_i:
            rc ^= v
    fixed_a = ra ^ (C if s else 0) ^ (E if t else 0)
    fixed_c = rc ^ (J if s else 0) ^ (G if t else 0) ^ (D if delta else 0)
    assert fixed_a == (J if iota else 0)
    assert fixed_c == 0
    assert (iotap ^ alpha) == 0

assert satisfied == 16
# Direct exact finite verification of the original linear-algebra statement.
# Work in Q = V/W.  Membership of a class in K is exactly membership in W.
def rref(rows, n):
    rows = list(rows)
    pivots = []
    rr = 0
    for col in range(n):
        p = next((i for i in range(rr, len(rows)) if (rows[i] >> col) & 1), None)
        if p is None:
            continue
        rows[rr], rows[p] = rows[p], rows[rr]
        for i in range(len(rows)):
            if i != rr and ((rows[i] >> col) & 1):
                rows[i] ^= rows[rr]
        pivots.append(col)
        rr += 1
    return rows[:rr], pivots

W_rows, W_pivots = rref(rels + [xiP, xiQ], N)
nonpivots = [i for i in range(N) if i not in W_pivots]
qdim = len(nonpivots)
assert qdim == 17

def reduce_W(v):
    for wi, p in zip(W_rows, W_pivots):
        if (v >> p) & 1:
            v ^= wi
    return v

def q(v):
    red = reduce_W(v)
    z = 0
    for b, p in enumerate(nonpivots):
        if (red >> p) & 1:
            z |= 1 << b
    return z

# q has kernel W and is linear; check linearity on deterministic samples.
for i in range(N):
    for j in range(N):
        assert q((1 << i) ^ (1 << j)) == (q(1 << i) ^ q(1 << j))
for w in rels + [xiP, xiQ]:
    assert q(w) == 0

Tv = [q(shift(1 << i, a_shifts) ^ (1 << i)) for i in range(N)]
Tc = [q(shift(1 << i, c_shifts) ^ (1 << i)) for i in range(N)]
qC, qD, qE, qG, qJ = [q(v) for v in basis]

def q_comb(cf):
    z = 0
    for cf_i, v in zip(cf, basis):
        if cf_i:
            z ^= v
    return q(z)

def equations_for(cols, const):
    eqs = []
    for b in range(qdim):
        mask = ((const >> b) & 1) << N
        for i, col in enumerate(cols):
            if (col >> b) & 1:
                mask |= 1 << i
        eqs.append(mask)
    return eqs

def solve_affine(eqs):
    rows = list(eqs)
    pivots = []
    rr = 0
    for col in range(N):
        p = next((i for i in range(rr, len(rows)) if (rows[i] >> col) & 1), None)
        if p is None:
            continue
        rows[rr], rows[p] = rows[p], rows[rr]
        for i in range(len(rows)):
            if i != rr and ((rows[i] >> col) & 1):
                rows[i] ^= rows[rr]
        pivots.append(col)
        rr += 1
    for i in range(rr, len(rows)):
        if (rows[i] & ((1 << N) - 1)) == 0 and ((rows[i] >> N) & 1):
            return None
    particular = 0
    for i, p in enumerate(pivots):
        if (rows[i] >> N) & 1:
            particular |= 1 << p
    free = [i for i in range(N) if i not in pivots]
    homogeneous = []
    for f in free:
        y = 1 << f
        for i, p in enumerate(pivots):
            if (rows[i] >> f) & 1:
                y |= 1 << p
        homogeneous.append(y)
    return particular, homogeneous

def eval_affine(cols, const, x):
    z = const
    for i, col in enumerate(cols):
        if (x >> i) & 1:
            z ^= col
    return z

original_cases = 0
original_feasible = 0
original_bad = 0
for bits in range(1 << 10):
    cf = [(bits >> i) & 1 for i in range(10)]
    alpha, beta, gamma, eta, iota, alphap, betap, gammap, etap, iotap = cf
    ra_q = q_comb(cf[:5])
    rc_q = q_comb(cf[5:])
    for stdelta in range(8):
        s = stdelta & 1
        t = (stdelta >> 1) & 1
        delta = (stdelta >> 2) & 1
        f1 = ra_q ^ (qC if s else 0) ^ (qE if t else 0)
        f2 = rc_q ^ (qJ if s else 0) ^ (qG if t else 0) ^ (qD if delta else 0)
        eqs = equations_for(Tv, f1) + equations_for(Tc, f2)
        sol = solve_affine(eqs)
        original_cases += 1
        if sol is None:
            continue
        original_feasible += 1
        particular, homogeneous = sol
        con1const = qJ if iota else 0
        con2const = qJ if (iotap ^ alpha) else 0
        checks = [eval_affine(Tv, con1const, particular),
                  eval_affine(Tc, con2const, particular)]
        for h in homogeneous:
            checks.append(eval_affine(Tv, 0, h))
            checks.append(eval_affine(Tc, 0, h))
        if any(checks):
            original_bad += 1
        assert not any(checks), (bits, stdelta)

assert original_cases == 8192
assert original_feasible == 16
assert original_bad == 0
print('RESULT: ' + json.dumps({'functional_checks': 9, 'coefficient_cases': 8192, 'satisfied': satisfied, 'fixed_vector_identities': True, 'original_cases': original_cases, 'original_feasible': original_feasible, 'original_bad': original_bad}, sort_keys=True))
