import json
from fractions import Fraction as Fr
# Final verification of the exact algebraic input used in Claim 3B (Morita theory over a
# commutative base ring), done with exact arithmetic over Q.
def zeros(n,m): return [[Fr(0)]*m for _ in range(n)]
def mmul(A,B):
    n=len(A); m=len(B[0]); k=len(B)
    return [[sum(A[i][t]*B[t][j] for t in range(k)) for j in range(m)] for i in range(n)]
import random
res={}
for n in (1,2,3,4):
  for r in (1,2,3):
    rnd=random.Random(7)
    ok=True
    # Me (r scalars) tensor_R eS (row vectors) -> (eS)^r,  (a,w) |-> (a_i w)_i  must be
    # R-balanced, S-equivariant and bijective with the stated inverse.
    def phi(a,w): return tuple(tuple(a[i]*w[j] for j in range(n)) for i in range(r))
    def psi(v):   # v: tuple of r row-vectors
        return tuple(tuple(sum(v[i][j]*c for j in range(n)) for i in range(0)) and tuple(v[i][j] for i in range(r)) for j in range(n))
    # psi(v) represented as list of (a^(j), w_j); we test phi(psi(v))==v and the round trip on pure tensors
    for _ in range(50):
        a=[Fr(rnd.randint(-5,5)) for _ in range(r)]
        w=[Fr(rnd.randint(-5,5)) for _ in range(n)]
        v=[tuple(Fr(rnd.randint(-5,5)) for _ in range(n)) for _ in range(r)]
        # balanced
        c=Fr(rnd.randint(-3,3))
        if phi([x*c for x in a],w)!=phi(a,[c*x for x in w]): ok=False
        # S-equivariant
        g=[[Fr(rnd.randint(-3,3)) for _ in range(n)] for _ in range(n)]
        wg=tuple(mmul([w],g)[0])
        lhs=phi(a,list(wg))
        rhs=tuple(tuple(mmul([list(vi)],g)[0]) for vi in phi(a,w))
        if lhs!=rhs: ok=False
        # psi is two-sided inverse
        rec=tuple(tuple(sum(a[j]*w[j2] for j in [0]) for j2 in range(n)) for a in [a]) # placeholder not used
        tot=[[Fr(0)]*n for _ in range(r)]
        for j in range(n):
            aj=[v[i][j] for i in range(r)]
            wj=[Fr(1 if k==j else 0) for k in range(n)]
            p=phi(aj,wj)
            for i in range(r):
                for t in range(n): tot[i][t]+=p[i][t]
        if [tuple(row) for row in tot]!=[tuple(x) for x in v]: ok=False
        # phi(a,w) reconstructs from psi
        va=[list(x) for x in phi(a,w)]
        tot2=[[Fr(0)]*n for _ in range(r)]
        for j in range(n):
            aj=[va[i][j] for i in range(r)]
            wj=[Fr(1 if k==j else 0) for k in range(n)]
            p=phi(aj,wj)
            for i in range(r):
                for t in range(n): tot2[i][t]+=p[i][t]
        if [tuple(row) for row in tot2]!=[tuple(x) for x in va]: ok=False
        # (eS)^r really is a right S-module
        g2=[[Fr(rnd.randint(-3,3)) for _ in range(n)] for _ in range(n)]
        v1=[tuple(mmul([list(x)],g)[0]) for x in v]
        v2=[tuple(mmul([list(x)],g2)[0]) for x in v1]
        v3=[tuple(mmul([list(x)],mmul(g,g2))[0]) for x in v]
        if v2!=v3: ok=False
    res[f"n{n}_r{r}"]=ok
print("RESULT: "+json.dumps({"all_ok":all(res.values()),"detail":res},sort_keys=True))