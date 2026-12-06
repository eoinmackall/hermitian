import json, random, itertools
from sympy import Rational, symbols, Matrix, simplify

l, x1, x2, x3, r = symbols('l x1 x2 x3 r')

# ---- Part 1: degree-0 and degree-2 components of exp(-l/2)*ch(v), verified symbolically ----
def tm(a,b):  # multiply in the ring with all generators in cohomological degree 2, truncate at 3
    out={}
    for i,ci in a.items():
        for j,cj in b.items():
            if i+j<=3: out[i+j]=out.get(i+j,0)+ci*cj
    return out
E={0:Rational(1),1:-l/2,2:l**2/8,3:-l**3/48}
CH={0:r,1:x1,2:x2,3:x3}
M=tm(E,CH)
assert simplify(M[0]-r)==0
assert simplify(M[1]-(x1-r*l/2))==0
comp = {"deg0": str(M[0]), "deg2": str(simplify(M[1])), "deg4": str(simplify(M[2]))}

# test on a genuine line bundle: v=[L'] with c1(L')=c*l  => ch = 1 + c l + (c l)^2/2 + (c l)^3/6
vals=[]
for cval in [Rational(0),Rational(1),Rational(2),Rational(-3),Rational(5)]:
    CHn={0:Rational(1),1:cval*l,2:(cval*l)**2/2,3:(cval*l)**3/6}
    Mn=tm(E,CHn)
    # degree-2 component must equal c*l - l/2 = (c-1/2) l  (never 0 for integral c unless l=0)
    assert simplify(Mn[1]-(cval-Rational(1,2))*l)==0
    vals.append(str(simplify(Mn[1])))
assert all(v not in ("0",) for v in vals)

# ---- Part 2: lattice statement.  NS=ker(P:Z^n->Z^k) with P surjective (NS saturated, quotient free) ----
# "exists x1 in NS_Q with x1=(r/2)ell_Q"  <=>  P(r*ell) in 2*Z^k  <=> r*P(ell) even componentwise.
random.seed(20240817)
def rand_surj(k,n):
    while True:
        P=Matrix([[random.randint(-3,3) for _ in range(n)] for _ in range(k)])
        for cols in itertools.combinations(range(n),k):
            sub=P[:,cols]
            d=abs(sub[0]) if k==1 else abs(sub.det())
            if d==1: return P
odd_counterexamples=[]; equivalence_failures=[]
for _ in range(500):
    n=random.choice([2,3,4,5]); k=random.choice([1,2])
    if k>n: k=n
    P=rand_surj(k,n)
    ell=Matrix(n,1,[random.randint(-4,4) for _ in range(n)])
    Pe=[int(a) for a in P*ell]
    if all(a%2==0 for a in Pe):
        # excluded hypothesis: then ell in NS+2H.  Verify directly: find x in NS, m in H with ell=x+2m
        # take m supported on a unimodular column set
        done=False
        for cols in itertools.combinations(range(n),k):
            sub=P[:,cols]
            d=abs(sub[0]) if k==1 else abs(sub.det())
            if d==1:
                pe=Matrix(k,1,Pe); y=sub.solve(pe/2)
                m=[0]*n
                for i,c in enumerate(cols): m[c]=y[i]
                x=[int(ell[i]-2*m[i]) for i in range(n)]
                assert [sum(P[i,j]*x[j] for j in range(n)) for i in range(k)]==[0]*k
                done=True;break
        assert done
        continue
    for rr in [1,3,5,7,9,-1,-3,-5]:
        if all(a%2==0 for a in rr*pe for pe2 in [0]) if False else all((rr*a)%2==0 for a in Pe):
            odd_counterexamples.append((rr,Pe))
    # explicit forward/backward check of the equivalence for even r
    for rr in [0,2,4,6]:
        rhs=[rr*a for a in Pe]
        solvable=all(a%2==0 for a in rhs)
        if solvable:
            ok=False
            for cols in itertools.combinations(range(n),k):
                sub=P[:,cols]
                d=abs(sub[0]) if k==1 else abs(sub.det())
                if d==1:
                    y=sub.solve(Matrix(k,1,[a//2 for a in rhs]))
                    xv=[0]*n
                    for i,c in enumerate(cols): xv[c]=y[i]
                    assert [sum(P[i,j]*xv[j] for j in range(n)) for i in range(k)]==[a//2 for a in rhs]
                    ok=True;break
            if not ok: equivalence_failures.append((rr,Pe))
        else:
            # no solution: verify by brute force over a box that 2x-r*ell not in ker P
            rng=range(-6,7); viol=0
            for xs in itertools.product(rng,repeat=n):
                if xs[0]>3: break
                v=[sum(P[i,j]*(2*xs[j]) for j in range(n))-rr*Pe[i]*0 for i in range(k)]
                # careful: need P(2x - r*ell) = 2*P x - r*P ell ; compute properly
                v=[2*sum(P[i,j]*xs[j] for j in range(n))-rr*Pe[i] for i in range(k)]
                if all(t==0 for t in v): viol+=1
            if viol: equivalence_failures.append(("spurious",rr,Pe))
assert not odd_counterexamples, odd_counterexamples[:5]
assert not equivalence_failures, equivalence_failures[:5]
print("all checks passed")
print("RESULT: "+json.dumps({"components":comp,"line_bundle_deg2":vals,
      "odd_rank_examples_found":len(odd_counterexamples),
      "equivalence_failures":len(equivalence_failures),
      "trials":"500 random saturated sublattices, ell with P(ell) not 0 mod 2"},sort_keys=True))
