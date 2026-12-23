import json
from itertools import combinations

pairs = [(1,0),(0,1),(1,1),(1,2),(1,3),(2,1)]
cs = {0:(QQ(0),QQ(0),QQ(0)),
      1:(QQ(-3)/4,QQ(-1)/2,QQ(-1)/4),
      2:(QQ(-1)/2,QQ(-1),QQ(-1)/2),
      3:(QQ(-1)/4,QQ(-1)/2,QQ(-3)/4)}
G = [(u,v) for u in range(4) for v in range(4)]
zero = (0,0)
def add(a,b): return ((a[0]+b[0])%4,(a[1]+b[1])%4)
def kpair(g,j):
    a,b = pairs[j]
    return (g[0]*a+g[1]*b)%4

def pvec(g):
    out = matrix(QQ,20,1)
    if g == zero: return out
    out[0] = 2
    for j in range(6):
        c = cs[kpair(g,j)]
        for i in range(3): out[2+3*j+i] = c[i]
    return out

def T(g):
    M = matrix(QQ,20)
    for i in range(20): M[i,i] = 1
    M[:,1] = pvec(g)
    M[1,1] += 1
    for j in range(6):
        shift = kpair(g,j)
        for k in range(1,4):
            dest = (k+shift)%4
            col = vector(QQ,20)
            if dest == 0:
                col[0] = 1
                for i in range(1,4): col[2+3*j+i-1] = -1
            else:
                col[2+3*j+dest-1] = 1
            M[:,2+3*j+k-1] = col
    return M

# The formulas are a representation and satisfy the section cocycle.
for g in G:
    for h in G:
        assert T(g)*T(h) == T(add(g,h))
        assert T(g)*pvec(h) == pvec(add(g,h))-pvec(g)

# A basis of N=L+Z p_P+Z p_Q, computed from [I,p_P,p_Q].
A = matrix(QQ,20,22)
for i in range(20): A[i,i] = 1
A[:,20] = pvec((1,0))
A[:,21] = pvec((0,1))
Ai = matrix(ZZ,[[4*A[i,j] for j in range(22)] for i in range(20)])
E = Ai.transpose().echelon_form()
rows = [i for i in range(E.nrows()) if any(E[i,j] != 0 for j in range(E.ncols()))]
assert len(rows) == 20
B = E[rows,:].transpose()
assert B.det() == 2^36
Y = B.solve_right(4*A)
assert all(Y[i,j].denominator() == 1 for i in range(20) for j in range(22))

# Integral action matrices on this basis.
coords = {}
for g in G:
    X = B.solve_right(T(g)*B)
    assert B*X == T(g)*B
    assert all(X[i,j].denominator() == 1 for i in range(20) for j in range(20))
    coords[g] = matrix(ZZ,[[X[i,j] for j in range(20)] for i in range(20)])
for g in G:
    for h in G:
        assert coords[add(g,h)] == coords[g]*coords[h]

# Exhaustively enumerate the order-eight subgroups (the index-two subgroups).
subgroups = []
for tup in combinations(G,8):
    H = set(tup)
    if zero in H and all(add(a,b) in H for a in H for b in H):
        subgroups.append(frozenset(H))
assert len(subgroups) == 3

out = []
for H in sorted(subgroups, key=lambda z: sorted(z)):
    # Fixed vectors are the common kernel of all h-1, h in H.
    M2 = None
    MQ = None
    for h in H:
        D = coords[h] - matrix.identity(ZZ,20)
        D2 = matrix(GF(2),[[int(D[i,j])%2 for j in range(20)] for i in range(20)])
        DQ = matrix(QQ,D)
        M2 = D2 if M2 is None else M2.stack(D2)
        MQ = DQ if MQ is None else MQ.stack(DQ)
    r2 = M2.rank()
    rQ = MQ.rank()
    dim2 = 20-r2
    invQ = 20-rQ
    assert invQ == 4
    assert r2 == 14 and dim2 == 6
    out.append({'subgroup':sorted(H),'mod2_rank_of_stacked_h_minus_1':int(r2),
                'fixed_dim_F2':int(dim2),'integral_invariant_rank':int(invQ)})

print('RESULT: ' + json.dumps({'checks':'representation, cocycle, integral overlattice action, exhaustive three index-two subgroups','results':out},sort_keys=True))