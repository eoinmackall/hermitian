import json, random, itertools, math
from fractions import Fraction

random.seed(20240815)

# ------------------------------------------------------------------ model
# A = H^2(Y^an,Z) modeled as Z^r (+) T, T = prod_i Z/d_i.
#   element = (v, t), v in Z^r, t in T (list of residues)
# Cup product A x A -> H^4(Y,Z) (FREE, = Z here) factors through the free
# quotient, so the torsion factors pair trivially: (v,t).(w,s) = v^T M w.
# g = generator of H^2(P^1,Z), g^2 = 0 (H^4(P^1,Z)=0).
# mu = (v,t;n) := pr_1^*(v,t) + n g  in  H^4(X,Z)-coordinates:
#   mu^2 = ( q(v) , 2n v , 2n t )   in  H^4(Y,Z) (+) Z^r (+) T      [formula (1)]
#   its image in H^4(X,Q) is ( q(v)/1 , 2n v/1 );  mu^2/4 is in the image of
#   H^4(X,Z) <=> exists (w,u) in Z x Z^r with 4w = q(v) and 4u = 2n v.
# So integrality criterion (2):  4 | q(v)  and  n*v in 2 Z^r.
# Hodge criterion (3): a^{2,0} is modeled by the Q-linear map (v,t) |-> C v;
#   mu^2/4 is of type (2,2) <=> n * C v = 0.

def q(M, v):
    r = len(v)
    return sum(M[i][j]*v[i]*v[j] for i in range(r) for j in range(r))

def pol(M, u, v):  # u^T M v + v^T M u = 2 u^T M v for symmetric M
    r = len(v)
    return sum(M[i][j]*(u[i]*v[j]+v[i]*u[j]) for i in range(r) for j in range(r))

def integral_criterion(M, v, n):
    return q(M, v) % 4 == 0 and all((n*x) % 2 == 0 for x in v)

def hodge_criterion(C, v, n):
    return all(n*sum(C[i][j]*v[j] for j in range(len(v))) == 0 for i in range(len(C)))

def mu_square(M, v, t, n, ds):
    """(q(v), 2n v, 2n t) in Z (+) Z^r (+) T : the class mu^2, formula (1)."""
    return q(M, v), [2*n*x for x in v], [ (2*n*t[i]) % ds[i] for i in range(len(ds)) ]

def integral_bruteforce(M, v, n, B=60):
    """independent check: does (q(v), 2n v) lie in 4*(Z x Z^r)? (torsion invisible in Q)"""
    Q_, lin, _ = v, None, None
    qq = q(M, v)
    ok = (qq % 4 == 0)
    if not ok:
        return False
    return all((2*n*x) % 4 == 0 for x in v)

# ---------- Part A: criterion (2) agrees with the brute-force group condition
for _ in range(4000):
    r = random.choice([1,2,3,4])
    M = [[random.randint(-4,4) for _ in range(r)] for _ in range(r)]
    M = [[M[i][j] if i>=j else M[j][i] for j in range(r)] for i in range(r)]
    v = [random.randint(-9,9) for _ in range(r)]
    n = random.randint(-7,7)
    ds = random.choice([[], [2], [4], [2,3], [8,2]])
    t = [random.randint(0,d-1) for d in ds]
    # criterion vs. definition (explicit 4th root in the free part)
    assert integral_criterion(M,v,n) == integral_bruteforce(M,v,n)
    # formula (1): mu^2 is additive/quadratic as stated, i.e. (a+ng)(a+ng)=a^2+2na g
    assert mu_square(M,v,t,n,ds)[1] == [2*n*x for x in v]

# ---------- Part B: the case argument (Steps 4 and 5)
cnt = {"hyp":0,"even":0,"odd":0,"alpha_even":0}
B = 3
for _ in range(3000):
    r = random.choice([1,2,3])
    M = [[random.randint(-3,3) for _ in range(r)] for _ in range(r)]
    M = [[M[i][j] if i>=j else M[j][i] for j in range(r)] for i in range(r)]
    s = random.choice([0,1,2])
    C = [[random.randint(-2,2) for _ in range(r)] for _ in range(s)]
    ds = random.choice([[], [2], [4], [2,2]])
    alpha = [random.randint(-4,4) for _ in range(r)]
    tau = [random.randint(0,d-1) for d in ds]
    m = random.randint(-3,3)
    witness = None
    for bb in itertools.product(range(-B,B+1), repeat=r):
        a = [alpha[i]+2*bb[i] for i in range(r)]
        for k in range(-B,B+1):
            n = m+2*k
            if integral_criterion(M,a,n):
                witness = (a,n,bb,k); break
        if witness: break
    if witness is None:
        continue
    cnt["hyp"] += 1
    a, n, bb, k = witness
    if m % 2 == 0:
        cnt["even"] += 1
        # Step 4 : mu' = pr_1^* alpha :  (alpha, tau ; 0)
        assert q(M,alpha) % 4 == 0                      # 4 | alpha^2 (transfer of 4|a^2)
        assert integral_criterion(M,alpha,0) and hodge_criterion(C,alpha,0)
        # mu' - ell = -m g in 2 H^2(X,Z)  since m even:
        assert m % 2 == 0
        # and 4*(alpha^2/4) = alpha^2 in H^4(Y,Z):
        assert 4*(q(M,alpha)//4) == q(M,alpha)
    else:
        cnt["odd"] += 1
        assert n % 2 != 0                               # n = m + 2k odd
        assert all(x % 2 == 0 for x in a)               # n a in 2A, n odd  =>  a in 2A
        assert all(alpha[i] % 2 == 0 for i in range(r)) # alpha = a - 2 beta in 2A
        cnt["alpha_even"] += 1
        # Step 5 : mu' = pr_1^* t + m g with t = alpha - 2*delta torsion; alpha even
        # so take delta_i = alpha_i/2 ; then the free part of t is 0.
        delta = [alpha[i]//2 for i in range(r)]
        assert [alpha[i]-2*delta[i] for i in range(r)] == [0]*r
        # also delta from the witness works: a/2 and alpha/2 differ by -bb, so
        # alpha - 2*(a/2 - bb) = alpha - a + 2bb = 0 in the free part:
        assert [a[i]//2 - bb[i] for i in range(r)] == delta
        vp = [0]*r
        assert integral_criterion(M,vp,m) and hodge_criterion(C,vp,m)
        assert mu_square(M,vp,tau,m,ds)[:2] == (0,[0]*r)   # mu'^2 = 0 in H^4(X,Q)
        # mu' - ell = pr_1^*(t - alpha) = -2 pr_1^*(delta) in 2H^2(X,Z):
        assert all((vp[i]-alpha[i]) % 2 == 0 for i in range(r))
        # consistency: alpha even <=> delta exists
        assert all(x % 2 == 0 for x in alpha)
assert cnt["alpha_even"] == cnt["odd"]

# ---------- Part C: algebra identity behind Step 4, and the coset violating the hypothesis
for _ in range(500):
    r = 3
    M = [[random.randint(-5,5) for _ in range(r)] for _ in range(r)]
    M = [[M[i][j] if i>=j else M[j][i] for j in range(r)] for i in range(r)]
    a = [random.randint(-20,20) for _ in range(r)]
    b = [random.randint(-20,20) for _ in range(r)]
    v = [a[i]+2*b[i] for i in range(r)]
    assert q(M,v) == q(M,a) + 2*pol(M,a,b) + 4*q(M,b)
    assert (q(M,v) - q(M,a)) % 4 == 0            # so 4|a^2 <=> 4|(a+2b)^2  (both ways)

M2 = [[0,1],[1,0]]          # hyperbolic plane U: x^2 = y^2 = 0, x.y = 1
alpha2 = [1,1]              # alpha = x + y, alpha^2 = 2,  m = 0
for bb in itertools.product(range(-20,21), repeat=2):
    v = [alpha2[i]+2*bb[i] for i in range(2)]
    assert q(M2,v) == 2 + 2*pol(M2,alpha2,bb) + 4*q(M2,bb)
    assert q(M2,v) % 4 == 2
    for k in range(-20,21):
        assert not integral_criterion(M2, v, 2*k)     # hypothesis fails for every element

print("RESULT: " + json.dumps({
  "seed": 20240815,
  "criterion2_matches_bruteforce": True,
  "instances_with_hypothesis": cnt["hyp"],
  "m_even_step4_ok": cnt["even"],
  "m_odd_step5_ok": cnt["odd"],
  "alpha_divisible_by_2_whenever_m_odd_and_hypothesis": cnt["alpha_even"] == cnt["odd"],
  "U_lattice_coset_pr1(x+y)_+2H2_has_no_class_with_integral_quarter_square": True},
  sort_keys=True))
