import itertools, json

# Gram matrix of M in the ordered basis (f,h,u1,u2,t1,t2).
GM = [[0,4,0,0,0,0], [4,-4,0,0,0,0], [0,0,-4,0,0,0],
      [0,0,0,-4,0,0], [0,0,0,0,4,0], [0,0,0,0,0,4]]

def mgram_dot(x, y):
    return sum(x[i]*GM[i][j]*y[j] for i in range(6) for j in range(6))

def pairings_mod8(x, G):
    """x dot e_j modulo 8, in the basis encoded by G."""
    return tuple(sum(x[i]*G[i][j] for i in range(6)) % 8 for j in range(6))

def square_mod8(x, G):
    value = sum(x[i]*G[i][i]*x[i] for i in range(6))
    value += 2*sum(x[i]*G[i][j]*x[j] for i in range(6) for j in range(i+1,6))
    return value % 8

def different_mod2(x, y):
    return any((a-b)%2 for a,b in zip(x,y))

cases = []
for a,c,d,p,q in itertools.product(range(2), repeat=5):
    # Exhaustive forms for 2*ell after reducing its M-coordinates modulo 2.
    if (p,q)==(0,0) or (c+d-p-q)%2:
        continue
    C = [a,0,c,d,p,q]  # C = 2*ell in M-coordinates
    removed = 4 if p else 5  # remove t1 when p=1, otherwise t2 (q=1)
    kept = [i for i in range(6) if i != removed]
    # A basis of Lambda is (kept five M-basis vectors, ell).  The last
    # two coordinates thus span Lambda modulo (N+2Lambda).
    G = [[0]*6 for _ in range(6)]
    for i in range(5):
        for j in range(5):
            G[i][j] = GM[kept[i]][kept[j]]
    for i in range(5):
        numerator = sum(C[k]*GM[k][kept[i]] for k in range(6))
        assert numerator%2 == 0
        G[i][5] = G[5][i] = numerator//2
    assert mgram_dot(C,C)%4 == 0
    G[5][5] = mgram_dot(C,C)//4
    # All pairings in Lambda are even, and f=e_1 pairs with them by multiples of 4.
    assert all(value%2 == 0 for row in G for value in row)
    assert all(G[i][0]%4 == 0 for i in range(6))
    assert G[5][5]%2 == 0

    # S is the set of residue vectors (v-nf).e_j modulo 8 with v in N
    # and n in {0,1}.  It is exactly the set needed for the relation in the
    # statement: x admits such v,n iff (x.e_j)_j belongs to S.
    S = set()
    for vv in itertools.product(range(4), repeat=4):
        for nn in range(2):
            w = [vv[0]-nn, vv[1], vv[2], vv[3], 0, 0]
            S.add(pairings_mod8(w,G))
    assert len(S) <= 512

    entries = []  # (coordinates mod 4, pairing vector mod 8, relation_exists)
    for X in itertools.product(range(4), repeat=6):
        P = pairings_mod8(X,G)
        is_A = (X[4]%2 == 0 and X[5]%2 == 0 and
                all(value%4 == 0 for value in P) and
                square_mod8(X,G) == 0 and P[0] == 4)
        entries.append((X,P,P in S,is_A))

    hypotheses = [(X,P) for X,P,H,A in entries if A and H]
    good = [(X,P) for X,P,H,A in entries if A and not H]
    # This is the finite computation of the desired conclusion: for every
    # residue satisfying all hypotheses, find a good residue in another
    # mod-2 class (hence a different element modulo 2*Lambda).
    for X,P in hypotheses:
        choices = [Y for Y,Q in good if different_mod2(X,Y)]
        assert choices, ('no conclusion', [a,c,d,p,q], X)
    cases.append({'coefficients_acdpq':[a,c,d,p,q],
                  'residue_count':len(entries),
                  'hypothesis_count':len(hypotheses),
                  'good_count':len(good),
                  'example_z0_mod4':list(hypotheses[0][0]) if hypotheses else None,
                  'example_z1_mod4':list(good[0][0]) if good else None})

    # Check two published explicit examples as additional safeguards on the
    # basis coordinates and on the finite relation test.
    if [a,c,d,p,q] == [1,0,1,1,0]:  # ell=(f+u2+t1)/2
        # Basis (f,h,u1,u2,t2,ell), t1=2ell-f-u2.
        # z0=h+u2, z1=h+3t1=(-3)f+h-3u2+6ell.
        z0 = (0,1,0,1,0,0)
        z1 = tuple(x%4 for x in (-3,1,0,-3,0,6))
        e0 = next(e for e in entries if e[0]==z0)
        e1 = next(e for e in entries if e[0]==z1)
        assert e0[3] and e0[2]       # A(z0), relation exists
        assert e1[3] and not e1[2]   # A(z1), no relation
        assert different_mod2(z0,z1)
    if [a,c,d,p,q] == [0,0,0,1,1]:  # ell=(t1+t2)/2
        # t1+t2=2ell-t2+t2=2ell; z1=f+h+u1+t1+t2=f+h+u1+2ell.
        z0 = (0,1,1,0,0,0)
        z1 = (1,1,1,0,0,2)
        e0 = next(e for e in entries if e[0]==z0)
        e1 = next(e for e in entries if e[0]==z1)
        assert e0[3] and e0[2]
        assert e1[3] and not e1[2]
        assert different_mod2(z0,z1)
    if [a,c,d,p,q] == [0,1,0,1,0]:  # ell=(u1+t1)/2
        # t1=2ell-u1, so z1=f+h+u1+u2+t1=f+h+u2+2ell.
        z0 = (0,1,0,1,0,0)
        z1 = (1,1,0,1,0,2)
        e0 = next(e for e in entries if e[0]==z0)
        e1 = next(e for e in entries if e[0]==z1)
        assert e0[3] and e0[2]
        assert e1[3] and not e1[2]
        assert different_mod2(z0,z1)

assert len(cases) == 12
assert sum(case['hypothesis_count'] for case in cases) > 0
print('RESULT: ' + json.dumps({'status':'all finite checks passed',
                               'case_count':len(cases),
                               'residues_per_case':4096,
                               'cases':cases}, sort_keys=True))
