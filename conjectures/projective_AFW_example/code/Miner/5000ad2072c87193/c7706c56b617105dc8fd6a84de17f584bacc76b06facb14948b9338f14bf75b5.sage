import random, json
random.seed(int(20240607))

# ================= exact Z-lattice membership: two INDEPENDENT routines =================
def egcd(a, b):
    old_r, r = a, b
    old_s, s = 1, 0
    old_t, t = 0, 1
    while r != 0:
        q = old_r // r
        old_r, r = r, old_r - q*r
        old_s, s = s, old_s - q*s
        old_t, t = t, old_t - q*t
    if old_r < 0:
        old_r, old_s, old_t = -old_r, -old_s, -old_t
    return old_r, old_s, old_t

def hnf_rows(gens, cols):
    A = [list(map(int, g)) for g in gens]
    n = len(A); r0 = 0
    for c in range(cols):
        piv = None
        for i in range(r0, n):
            if A[i][c] != 0:
                piv = i; break
        if piv is None:
            continue
        A[r0], A[piv] = A[piv], A[r0]
        for i in range(r0+1, n):
            if A[i][c] == 0:
                continue
            a = A[r0][c]; b = A[i][c]
            g, x, y = egcd(a, b)
            R0, Ri = A[r0], A[i]
            A[r0] = [x*R0[k] + y*Ri[k] for k in range(cols)]
            A[i]  = [(-b//g)*R0[k] + (a//g)*Ri[k] for k in range(cols)]
        if A[r0][c] < 0:
            A[r0] = [-t for t in A[r0]]
        r0 += 1
    A = [r for r in A if any(t != 0 for t in r)]
    pivcol = [next(k for k, t in enumerate(row) if t != 0) for row in A]
    for i in range(len(A)):
        j = pivcol[i]
        for h in range(i):
            if A[h][j] != 0:
                q = A[h][j] // A[i][j]
                if q:
                    A[h] = [A[h][k] - q*A[i][k] for k in range(cols)]
    return [tuple(r) for r in A], pivcol

def member_own(gens, v, cols):
    H, pivcol = hnf_rows(gens, cols)
    r = list(map(int, v))
    for i in range(len(H)):
        j = pivcol[i]
        if r[j] % H[i][j] != 0:
            return False
        q = r[j] // H[i][j]
        if q:
            r = [r[k] - q*H[i][k] for k in range(cols)]
    return all(t == 0 for t in r)

def member_sage(gens, v, cols):
    if len(gens) == 0:
        return all(int(t) == 0 for t in v)
    M = matrix(ZZ, gens)
    return vector(ZZ, [int(t) for t in v]) in M.row_module(ZZ)

def member(gens, v, cols):
    a = member_own(gens, v, cols); b = member_sage(gens, v, cols)
    assert a == b, ("membership routines disagree", gens, v)
    return a

# ---------- cross-check the two routines on random lattices ----------
random.seed(int(1234567))
for _ in range(400):
    g = random.randint(1, 5); d = random.randint(1, 5)
    gens = [vector(ZZ, [random.randint(-6, 6) for _ in range(d)]) for _ in range(g)]
    for _ in range(4):
        v = vector(ZZ, [random.randint(-8, 8) for _ in range(d)])
        member(gens, v, d)
    # also test an element that IS in the lattice
    coefs = [random.randint(-4, 4) for _ in range(g)]
    v = vector(ZZ, [sum(coefs[i]*int(gens[i][k]) for i in range(g)) for k in range(d)])
    assert member(gens, v, d) is True

# ================= graded ring models: Z[x0,x1,x2]/I, deg x_i = 2, truncated above deg 6 ====
def exps(deg):
    return [(a, b, deg-a-b) for a in range(deg+1) for b in range(deg+1-a)]
EX = {d: exps(d) for d in range(4)}
DIM = {d: len(EX[d]) for d in range(4)}
IDX = {d: {e: i for i, e in enumerate(EX[d])} for d in range(4)}

def prod(dA, va, dB, vb):
    """product of two homogeneous elements; 0 if total degree > 3 (truncation)"""
    dt = dA + dB
    if dt > 3:
        return vector(ZZ, [0]*DIM[0])
    A, B, C = EX[dA], EX[dB], EX[dt]
    res = vector(ZZ, [0]*len(C))
    for i, a in enumerate(A):
        ai = int(va[i])
        if ai == 0: continue
        for j, b in enumerate(B):
            bj = int(vb[j])
            if bj == 0: continue
            res[IDX[dt][(a[0]+b[0], a[1]+b[1], a[2]+b[2])]] += ai*bj
    return res

def zvec(d, k=0):
    return vector(ZZ, [0]*DIM[d])

def randvec(d, bound):
    return vector(ZZ, [random.randint(-bound, bound) for _ in range(DIM[d])])

def basis_vecs(d):
    return [vector(ZZ, [1 if i == j else 0 for i in range(DIM[d])]) for j in range(DIM[d])]

def torsion_invariants(gens, dim):
    if len(gens) == 0:
        return []
    M = matrix(ZZ, gens)
    S = M.smith_form()
    if isinstance(S, (list, tuple)):
        S = S[0]
    r = int(M.rank())
    return sorted([abs(int(S[i, i])) for i in range(r) if abs(int(S[i, i])) > 1])

def right_annihilator(gens, dim):
    """lattice of c in Z^dim with <c, g> = 0 for all g in gens"""
    if len(gens) == 0:
        return basis_vecs_of(dim)
    M = matrix(ZZ, gens)
    K = M.transpose().left_kernel()
    out = [vector(ZZ, [int(t) for t in b]) for b in K.basis()]
    for c in out:
        for g in gens:
            assert vector(ZZ, [int(t) for t in g]).dot_product(c) == 0
    assert len(out) == dim - M.rank()
    return out

def basis_vecs_of(n):
    return [vector(ZZ, [1 if i == j else 0 for i in range(n)]) for j in range(n)]

# ================================ random model search =====================================
random.seed(int(20240607))
TRIALS = 4000
kept = 0
trials_ok = 0
with_torsion4 = 0
with_torsion2 = 0
n_checks = 0
examples = []

for trial in range(TRIALS):
    # ---- build I_1 <= F_1, I_2 <= F_2 (containing F_1*I_1), I_3 <= F_3 (containing F_1*I_2 + F_2*I_1)
    r1 = random.choice([0, 1, 2, 2])
    I1 = [randvec(1, 3) for _ in range(r1)]
    I1 = [g for g in I1 if any(int(t) != 0 for t in g)]
    I2 = [prod(1, e, 1, g) for e in basis_vecs(1) for g in I1]
    for _ in range(random.choice([0, 1, 1, 2, 2])):
        I2.append(randvec(2, 3))
    I2 = [g for g in I2 if any(int(t) != 0 for t in g)]
    I3 = [prod(1, e, 2, g) for e in basis_vecs(1) for g in I2]
    I3 += [prod(1, g, 2, m) for g in I1 for m in basis_vecs(2)]
    for _ in range(random.choice([0, 0, 1])):
        I3.append(randvec(3, 3))
    I3 = [g for g in I3 if any(int(t) != 0 for t in g)]

    # ---- ideal conditions (independent membership check with two routines)
    ok = True
    for g in I1:
        for e in basis_vecs(1):
            if not member(I2, prod(1, e, 1, g), DIM[2]): ok = False
    for g in I2:
        for e in basis_vecs(1):
            if not member(I3, prod(1, e, 2, g), DIM[3]): ok = False
    for g in I1:
        for m in basis_vecs(2):
            if not member(I3, prod(1, g, 2, m), DIM[3]): ok = False
    if not ok:
        continue
    trials_ok += 1

    # ---- integration: a homomorphism L: F_3 -> Z vanishing on I_3
    Ann = right_annihilator(I3, DIM[3])
    if len(Ann) == 0:
        continue
    coef = [random.randint(-2, 2) for _ in Ann]
    Lvec = vector(ZZ, [sum(coef[i]*int(Ann[i][k]) for i in range(len(Ann))) for k in range(DIM[3])])
    if all(int(t) == 0 for t in Lvec):
        continue
    for g in I3:
        assert vector(ZZ, [int(t) for t in g]).dot_product(Lvec) == 0
    def L(a):
        return int(vector(ZZ, [int(t) for t in a]).dot_product(Lvec))

    b = randvec(1, 2); w = randvec(1, 2)
    d1 = randvec(2, 2); d2 = randvec(2, 2)
    def q(a):
        return L(prod(2, a, 1, w))
    # q well-defined on H^4 = F_2/I_2 and independent of w mod I_1
    for g in I2:
        assert q(g) == 0
    for g in I1:
        for m in basis_vecs(2):
            assert L(prod(2, m, 1, g)) == 0

    b2 = prod(1, b, 1, b)
    # ---- literal hypothesis, over the whole box (n1,n2) in {-3..3}^2
    box = range(-3, 4)
    hyp = all(q(b2 + n1*d1 + n2*d2) % 2 == 1 for n1 in box for n2 in box)
    # generator test (equivalent, since q is additive and D = Z d1 + Z d2)
    hyp_gen = (q(b2) % 2 == 1 and q(d1) % 2 == 0 and q(d2) % 2 == 0)
    assert hyp == hyp_gen, ("box test and generator test disagree", trial)
    if not hyp:
        continue

    kept += 1
    t4 = torsion_invariants(I2, DIM[2]); t2 = torsion_invariants(I1, DIM[1])
    if t4: with_torsion4 += 1
    if t2: with_torsion2 += 1

    # preimage in F_2 of  D + 2H^4  =  subgroup generated by (2,2)-classes and 2H^4
    J = [vector(ZZ, [int(t) for t in g]) for g in I2] + \
        [vector(ZZ, [int(t) for t in d1]), vector(ZZ, [int(t) for t in d2])] + \
        [2*e for e in basis_vecs(2)]

    assert member(J, b2, DIM[2]) is False      # b^2 not in Hdg + 2H^4   (lemma 8b6c72 in the model)

    xs = [vector(ZZ, [i, j, k]) for i in range(-2, 3) for j in range(-2, 3) for k in range(-2, 3)]
    xs += [vector(ZZ, [random.randint(-200, 200) for _ in range(3)]) for _ in range(60)]
    for xv in xs:
        x = vector(ZZ, [int(t) for t in basis_vecs(1)[0]])*0
        x = vector(ZZ, [0, 0, 0])
        x = vector(ZZ, [int(t) for t in xv])
        ell = b + 2*x
        ell2 = prod(1, ell, 1, ell)
        # exact algebraic identity  ell^2 - b^2 = 2*(x*ell + x*b)  in F_2
        assert ell2 - b2 - 2*(prod(1, x, 1, ell) + prod(1, x, 1, b)) == zvec(2)
        # q(ell^2) is odd, hence ell^2 not in D + 2H^4
        assert q(ell2) % 2 == 1
        assert member(J, ell2, DIM[2]) is False
        n_checks += 1

    if len(examples) < 6 and (t4 or t2):
        examples.append({"H2_torsion": [int(t) for t in t2], "H4_torsion": [int(t) for t in t4]})

RESULT = {"trials": int(TRIALS), "valid_rings": int(trials_ok), "kept_satisfying_hypothesis": int(kept),
          "kept_with_torsion_H4": int(with_torsion4), "kept_with_torsion_H2": int(with_torsion2),
          "total_ell_checks": int(n_checks), "counterexamples_found": int(0),
          "examples": examples, "seed": int(20240607)}
print("RESULT: " + json.dumps(RESULT, sort_keys=True))
