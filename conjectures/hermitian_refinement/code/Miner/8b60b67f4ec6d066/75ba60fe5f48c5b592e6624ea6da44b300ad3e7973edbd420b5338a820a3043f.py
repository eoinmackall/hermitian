from fractions import Fraction
import json

# ---------- Local I_4 correction vectors and d-table ----------
gamma = {
    0: (Fraction(0), Fraction(0), Fraction(0)),
    1: (Fraction(-3,4), Fraction(-1,2), Fraction(-1,4)),
    2: (Fraction(-1,2), Fraction(-1), Fraction(-1,2)),
    3: (Fraction(-1,4), Fraction(-1,2), Fraction(-3,4)),
}
d = {}
for j in range(4):
    for k in range(4):
        jk = (j+k) % 4
        v = tuple(gamma[jk][t] - gamma[j][t] - gamma[k][t] for t in range(3))
        assert all(x.denominator == 1 for x in v)
        d[(j,k)] = tuple(int(x) for x in v)

assert d[(1,1)] == (1,0,0)
assert d[(1,2)] == (1,1,0)
assert d[(1,3)] == (1,1,1)
assert d[(2,2)] == (1,2,1)
assert d[(2,3)] == (0,1,1)
assert d[(3,3)] == (0,0,1)
for j in range(4):
    assert d[(0,j)] == (0,0,0) and d[(j,0)] == (0,0,0)
    for k in range(4):
        assert d[(j,k)] == d[(k,j)]

# Verify A gamma(j) = e_j for the A_3 Cartan matrix.
A = [[-2,1,0],[1,-2,1],[0,1,-2]]
for j in (1,2,3):
    sol = tuple(sum(A[r][s]*gamma[j][s] for s in range(3)) for r in range(3))
    assert sol == tuple(1 if r == j-1 else 0 for r in range(3))

dmod2 = {jk: tuple(x % 2 for x in v) for jk, v in d.items()}
expected_mod2 = {
    (1,1): (1,0,0),
    (1,2): (1,1,0),
    (1,3): (1,1,1),
    (2,2): (1,0,1),
    (2,3): (0,1,1),
    (3,3): (0,0,1),
}
for jk, val in expected_mod2.items():
    assert dmod2[jk] == val

# ---------- F_2 vectors in V = F_2^22 ----------
# basis order: o, f, p, q, then a_i,b_i,c_i for i=1..6
names = ['o', 'f', 'p', 'q']
for i in range(1,7):
    names += [f'a{i}', f'b{i}', f'c{i}']
idx = {name: i for i, name in enumerate(names)}
assert len(names) == 22

def vec(*terms):
    m = 0
    for name in terms:
        m ^= 1 << idx[name]
    return m

def bit(name):
    return 1 << idx[name]

o = bit('o')
fvec = bit('f')
pvec = bit('p')
qvec = bit('q')

def comp(i, t):
    # t=0 -> a, 1 -> b, 2 -> c
    return bit([f'a{i}', f'b{i}', f'c{i}'][t])

# Relations r_P, r_Q
rP = 0
rQ = 0
for i in [1,2,5,6]:
    rP ^= comp(i,0) ^ comp(i,2)
for i in [3,4,5,6]:
    rQ ^= comp(i,0) ^ comp(i,2)
assert rP != 0 and rQ != 0 and rP != rQ

# ---------- Shift action on a_i,b_i,c_i, with f additions ----------
def shift_triple_image(dval, which):
    # Input basis vector C_1, C_2, or C_3; expressed mod 2 in (a,b,c).
    x,y,z = [(1,0,0), (0,1,0), (0,0,1)][which]
    if dval == 0:
        out = (x,y,z); fa = 0
    elif dval == 1:
        out = (z, x^z, y^z); fa = z
    elif dval == 2:
        out = (y^z, y, x^y); fa = y
    else: # dval == 3
        out = (x^y, x^z, x); fa = x
    assert all(a in (0,1) for a in out) and fa in (0,1)
    return out, fa

def image_from_triple(i, dval, which):
    out, fa = shift_triple_image(dval, which)
    m = 0
    if out[0]: m ^= comp(i,0)
    if out[1]: m ^= comp(i,1)
    if out[2]: m ^= comp(i,2)
    if fa: m ^= fvec
    return m

# Specializations
pspec = [1,1,0,2,1,3]
qspec = [0,2,1,1,1,1]
tspec = [(2*q) % 4 for q in qspec]   # specializations of 2Q
assert tspec == [0,0,2,2,2,2]

# ---------- Linear maps sigma=T_P and tau=T_{2Q} on V ----------
sig_img = [0]*22
tau_img = [0]*22

# Scalar/section basis images
sig_img[idx['o']] = pvec
sig_img[idx['f']] = fvec
sig_img[idx['p']] = vec('o','a1','a2','a4','c4','a5','c6')
sig_img[idx['q']] = vec('p','q','o','a2','b2','a4','b4','a5','a6','b6','c6')

tau_img[idx['o']] = vec('o','a2','c2','a3','a4','a5','a6')
tau_img[idx['f']] = fvec
tau_img[idx['p']] = vec('p','a2','c2','a3','c4','b5','a6','b6','c6')
tau_img[idx['q']] = vec('q','a2','c2','b3','b4','b5','b6')

# Component basis images
for i in range(1,7):
    d_s = pspec[i-1]
    d_t = tspec[i-1]
    for which, letter in enumerate(['a','b','c']):
        sig_img[idx[f'{letter}{i}']] = image_from_triple(i, d_s, which)
        tau_img[idx[f'{letter}{i}']] = image_from_triple(i, d_t, which)

# ---------- Verify all section-sum images from the d-table ----------
def d_mod_vec(i, j, k):
    out = dmod2.get((j%4,k%4), (0,0,0))
    m = 0
    for t in range(3):
        if out[t]: m ^= comp(i,t)
    return m

sum_pp = 0
sum_qq = 0
sum_pq = 0
sum_pt = 0
sum_qt = 0
for i in range(1,7):
    pi = pspec[i-1]
    qi = qspec[i-1]
    ti = tspec[i-1]
    sum_pp ^= d_mod_vec(i, pi, pi)
    sum_qq ^= d_mod_vec(i, qi, qi)
    sum_pq ^= d_mod_vec(i, pi, qi)
    sum_pt ^= d_mod_vec(i, pi, ti)
    sum_qt ^= d_mod_vec(i, qi, ti)

# Explicit checks of the sums used below.
assert sum_pp == vec('a1','a2','a4','c4','a5','c6')
assert sum_qq == vec('a2','c2','a3','a4','a5','a6')
assert sum_pq == vec('a2','b2','a4','b4','a5','a6','b6','c6')
assert sum_pt == vec('a4','c4','a5','b5','b6','c6')
assert sum_qt == vec('a3','b3','a4','b4','a5','b5','a6','b6')

# [2P], [P+Q], [2Q]
assert sig_img[idx['p']] == o ^ sum_pp
assert sig_img[idx['q']] == pvec ^ qvec ^ o ^ sum_pq
assert tau_img[idx['o']] == o ^ sum_qq

# [P+2Q] and [Q+2Q]=[3Q], now explicitly checked against the d-table.
assert tau_img[idx['p']] == pvec ^ tau_img[idx['o']] ^ o ^ sum_pt
assert tau_img[idx['q']] == qvec ^ tau_img[idx['o']] ^ o ^ sum_qt

# ---------- Relations from 2P+2P=O and 2Q+2Q=O ----------
sum_2p2p = 0
sum_2q2q = 0
for i in range(1,7):
    jp = (2*pspec[i-1]) % 4
    jq = (2*qspec[i-1]) % 4
    sum_2p2p ^= d_mod_vec(i, jp, jp)
    sum_2q2q ^= d_mod_vec(i, jq, jq)
assert sum_2p2p == rP
assert sum_2q2q == rQ

# ---------- F_2 linear algebra ----------
def rank_f2(columns):
    basis = {}
    for x in columns:
        y = x
        while y:
            h = y.bit_length()-1
            if h in basis:
                y ^= basis[h]
            else:
                basis[h] = y
                break
    return len(basis)

# Quotient modulo span{rP,rQ}; rP uses a1 pivot, rQ uses a3 pivot.
pivot1 = idx['a1']
pivot2 = idx['a3']
assert ((rP >> pivot1) & 1) == 1 and ((rP >> pivot2) & 1) == 0
assert ((rQ >> pivot1) & 1) == 0 and ((rQ >> pivot2) & 1) == 1

def quotient_rep(v):
    if (v >> pivot1) & 1:
        v ^= rP
    if (v >> pivot2) & 1:
        v ^= rQ
    return v

assert quotient_rep(rP) == 0 and quotient_rep(rQ) == 0
assert rank_f2([rP, rQ]) == 2

def apply_linear(img, v):
    out = 0
    x = v
    while x:
        lb = x & -x
        pos = lb.bit_length()-1
        out ^= img[pos]
        x ^= lb
    return out

# L(v) = (sigma(v)+v mod R, tau(v)+v mod R)
Lcols = []
for j in range(22):
    e = 1 << j
    ds = quotient_rep(apply_linear(sig_img, e) ^ e)
    dt = quotient_rep(apply_linear(tau_img, e) ^ e)
    Lcols.append(ds | (dt << 22))

rankL = rank_f2(Lcols)
dim_W = 22 - rankL
dim_fixed_quotient = dim_W - 2
assert rankL == 14
assert dim_W == 8
assert dim_fixed_quotient == 6

# Verify that sigma and tau preserve span{rP,rQ}.
Rvecs = (0, rP, rQ, rP ^ rQ)
for generator_img in (sig_img, tau_img):
    assert apply_linear(generator_img, rP) in Rvecs
    assert apply_linear(generator_img, rQ) in Rvecs

res = {
    "basis_dim": 22,
    "relations": [rP, rQ],
    "rank_L": rankL,
    "dim_W": dim_W,
    "dim_fixed_NS_mod2_quotient": dim_fixed_quotient,
    "tau_p_checked_from_d_table": True,
    "tau_q_checked_from_d_table": True,
    "rP_hex": hex(rP),
    "rQ_hex": hex(rQ)
}
print("RESULT: " + json.dumps(res, sort_keys=True))
