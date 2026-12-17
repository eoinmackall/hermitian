import json
from sage.all import *

# G = C4 x C4, elements (a,b), 0<=a,b<4
G = [(a,b) for a in range(4) for b in range(4)]
IDX = {g:i for i,g in enumerate(G)}
N = len(G)
def mul(g,h): return ((g[0]+h[0])%4,(g[1]+h[1])%4)
def inv(g): return ((-g[0])%4,(-g[1])%4)
def gpow(g,k): return ((g[0]*k)%4,(g[1]*k)%4)

def zr(): return [0]*N
def gr_mul(u,v):
    r = zr()
    for i,a in enumerate(u):
        if a:
            for j,b in enumerate(v):
                if b: r[IDX[mul(G[i],G[j])]] += a*b
    return r
def gr_add(u,v): return [a+b for a,b in zip(u,v)]
def gr_neg(u): return [-a for a in u]
def scalar(k):
    u = zr(); u[IDX[(0,0)]] = k; return u
ONE = scalar(1)
def gr_sum(powers):
    r = zr()
    for g in powers: r[IDX[g]] += 1
    return r
t=(1,0); s=(0,1)
tminus1 = gr_add(gr_sum([t]), gr_neg(ONE))
sminus1 = gr_add(gr_sum([s]), gr_neg(ONE))
Nt = gr_sum([gpow(t,k) for k in range(4)])
Ns = gr_sum([gpow(s,k) for k in range(4)])
eps = lambda u: sum(u) % 2

def leftmult(u):
    """matrix of left multiplication by u on ZG (columns: basis h, rows: basis m)"""
    M = matrix(ZZ, N, N)
    for h in range(N):
        for a in range(N):
            if u[a]:
                M[IDX[mul(G[a],G[h])], h] = u[a]
    return M

# periodic resolution of Z over Z[C4]: d_i = (x-1) for i odd, N_x for i even >=2
def dt(i):  return tminus1 if (i%2==1) else Nt
def ds(j):  return sminus1 if (j%2==1) else Ns

def blocks(n):
    """returns dict {(tgtblock,srcblock): group ring element} for d_n: P_n -> P_{n-1}
       P_n basis blocks: (i,j) with i+j=n ; each block is ZG of rank N"""
    B = {}
    for i in range(n+1):
        j = n-i
        if i >= 1:
            u = dt(i)
            key = ((i-1,j),(i,j))
            B[key] = gr_add(B.get(key, zr()), u)
        if j >= 1:
            u = ds(j)
            if i % 2 == 1: u = gr_neg(u)
            key = ((i,j-1),(i,j))
            B[key] = gr_add(B.get(key, zr()), u)
    return B

def blocks_to_matrix(B, n):
    src = [(i,n-i) for i in range(n+1)]
    tgt = [(i,n-1-i) for i in range(n)]
    M = matrix(ZZ, N*len(tgt), N*len(src))
    for (tb,sb),u in B.items():
        M += block_matrix(tb,sb,u,src,tgt)
    return M

def block_matrix(tb,sb,u,src,tgt):
    M = matrix(ZZ, N*len(tgt), N*len(src))
    LM = leftmult(u)
    r0 = N*tgt.index(tb); c0 = N*src.index(sb)
    M[r0:r0+N, c0:c0+N] = LM
    return M

def blocks_to_F2(B, n):
    src = [(i,n-i) for i in range(n+1)]
    tgt = [(i,n-1-i) for i in range(n)]
    M = matrix(GF(2), len(tgt), len(src))
    for (tb,sb),u in B.items():
        M[tgt.index(tb), src.index(sb)] = eps(u)
    return M

MAXN = 6
Ms = {}
for n in range(1, MAXN+2):
    Ms[n] = blocks_to_matrix(blocks(n), n)

# check d^2 = 0
d2ok = all((Ms[n]*Ms[n+1]) == 0 for n in range(1, MAXN+1))
assert d2ok, "d^2 != 0"

# exactness over Z: H_n = ker d_n / im d_{n+1} = 0 for n>=1 ;  H_0 = Z
hom = {}
for n in range(1, MAXN+1):
    K = Ms[n].right_kernel().basis_matrix()
    Ib = matrix(ZZ, [list(v) for v in Ms[n+1].columns()]).hermite_form()
    Kb = K.hermite_form()
    # drop zero rows
    Kb_nz = matrix(ZZ, [list(r) for r in Kb.rows() if any(x!=0 for x in r)]) if Kb.nrows()>0 else Kb
    Ib_nz = matrix(ZZ, [list(r) for r in Ib.rows() if any(x!=0 for x in r)]) if Ib.nrows()>0 else Ib
    hom[n] = (Kb_nz == Ib_nz)
assert all(hom.values()), ("homology not trivial", hom)

# H_0 = coker(d_1) should be Z
sf = Ms[1].smith_form()
S = sf[0] if isinstance(sf, (tuple, list)) else sf
diag = [S[i,i] for i in range(min(S.nrows(),S.ncols()))]
H0ok = (len([d for d in diag if d==1]) == Ms[1].nrows()-1) and (0 in diag)
assert H0ok, ("H_0 not Z", diag)

# cochain complex over F_2 : C^n = Hom_{ZG}(P_n, F_2) = F_2^{n+1}
delta = {}
for n in range(0, MAXN+1):
    delta[n] = blocks_to_F2(blocks(n+1), n+1)
ranks = {}
for n in range(0, MAXN+1):
    rn = delta[n].rank()
    rprev = delta[n-1].rank() if n>=1 else 0
    ranks[n] = (int(rn), int(rprev), int((n+1) - rn - rprev))
dims = [ranks[n][2] for n in range(0, MAXN+1)]
assert dims == [n+1 for n in range(0, MAXN+1)], ("cohomology dims wrong", dims)
assert all(ranks[n][0]==0 for n in range(0, MAXN+1)), ranks

# ---- independent check: normalized bar resolution, degrees <= 2 ----
def bar_d(n):
    """matrix over F_2 for d: C^n -> C^{n+1} (inhomogeneous bar, trivial F_2 coeffs)"""
    src = [tuple() if n==0 else tuple(g for g in G)]
    import itertools
    S = list(itertools.product(G, repeat=n)) if n>0 else [tuple()]
    T = list(itertools.product(G, repeat=n+1))
    si = {x:i for i,x in enumerate(S)}; ti = {x:i for i,x in enumerate(T)}
    M = matrix(GF(2), len(T), len(S))
    for row,g in enumerate(T):
        terms = [g[1:]]                      # g_1 acts trivially on the coefficients
        for i in range(1, n+1):
            terms.append(g[:i-1] + (mul(g[i-1],g[i]),) + g[i+1:])
        terms.append(g[:n])                  # the last face
        for tm in terms:
            M[row, si[tm]] += 1
    return M

b1 = bar_d(0); b2 = bar_d(1); b3 = bar_d(2)
r0 = 0; r1 = int(b1.rank()); r2 = int(b2.rank()); r3 = int(b3.rank())
Hbar = []
for n,rk_prev,rk_next in [(0,r0,r1),(1,r1,r2),(2,r2,r3)]:
    Hbar.append(int(16**n - rk_next - rk_prev))
assert Hbar == [1,2,3], ("bar cohomology mismatch", Hbar)

res = dict(dim_H_p_F2 = dims, resolution_d2_zero = d2ok, exact = all(hom.values()),
           H0_is_Z = H0ok, bar_check_deg012 = Hbar,
           max_exactness_degree = int(MAXN))
print("RESULT: " + json.dumps(res, sort_keys=True))
