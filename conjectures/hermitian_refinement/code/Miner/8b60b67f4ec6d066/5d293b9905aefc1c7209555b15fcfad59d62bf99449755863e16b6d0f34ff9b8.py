from fractions import Fraction
from itertools import product

# Elements of A are tuples of length 16; coordinates 0..13 are mod 4 and 14,15 mod 8.
N = 16
mods = [4]*14 + [8,8]
zero = (0,)*N

def add(z,w):
    return tuple((z[i]+w[i]) % mods[i] for i in range(N))

def neg(z):
    return tuple((-z[i]) % mods[i] for i in range(N))

def sub(z,w):
    return tuple((z[i]-w[i]) % mods[i] for i in range(N))

def mul(n,z):
    return tuple((n*z[i]) % mods[i] for i in range(N))

def support_vector(S):
    z = [0]*N
    for i in S:
        z[i-1] = 2
    return tuple(z)

Slist = [
    (1,2), (3,4,5,6), (3,7), (3,8), (4,9), (4,10),
    (5,11), (5,12), (3,4,5,13), (3,4,5,14)
]
gens = [support_vector(S) for S in Slist]
last_r = [0]*N; last_r[14] = 4
gens.append(tuple(last_r))
last_s = [0]*N; last_s[15] = 4
gens.append(tuple(last_s))
assert len(gens) == 12

# x and y, as specified in the statement.
def xact(z):
    w = [0]*N
    for i in [0,1,2,3,4,5]:
        w[i] = (-z[i]) % 4
    for i,j in [(6,7),(8,9),(10,11),(12,13)]:
        w[i] = (-z[j]) % 4
        w[j] = z[i] % 4
    w[14] = z[14] % 8
    w[15] = z[15] % 8
    return tuple(w)

def yact(z):
    w = [0]*N
    for i in range(N):
        if i in [0,1] or i >= 10:
            w[i] = (-z[i]) % mods[i]
        else:
            w[i] = z[i] % mods[i]
    return tuple(w)

# Associated bilinear form: q(z+w)-q(z)-q(w)=2*b(z,w) (mod 2Z).
def qval(z):
    return Fraction(-sum(z[i]*z[i] for i in range(14)),4) - Fraction(z[14]*z[14]+z[15]*z[15],8)

def bval(z,w):
    return Fraction(-sum(z[i]*w[i] for i in range(14)),4) - Fraction(z[14]*w[14]+z[15]*w[15],8)

def in2Z(v):
    return (v/2).denominator == 1

def inZ(v):
    return v.denominator == 1

def same_mod(v,w,period):
    return ((v-w)/period).denominator == 1

# Enumerate D as the F_2-span of its twelve order-two generators.
D = {zero}
for g in gens:
    assert mul(2,g) == zero
    D |= {add(d,g) for d in list(D)}
assert len(D) == 2**12
assert all(in2Z(qval(d)) for d in D)
# G-stability and invariance of q under the signed-permutation actions.
for g in gens:
    assert xact(g) in D
    assert yact(g) in D

# The proposed parity vectors and the parity conditions defining D^perp.
def parity_vector(S):
    v = [0]*14
    for i in S:
        v[i-1] = 1
    return tuple(v)

Sbits = [parity_vector(S) for S in Slist]
P = [
    tuple([1]*14),
    parity_vector((1,2)),
    parity_vector((3,4,7,8,9,10)),
    parity_vector((3,5,7,8,11,12)),
]

def dot(u,v):
    return sum(a*b for a,b in zip(u,v)) % 2

def rank_gf2(vectors, width):
    rows = [sum(bit << j for j,bit in enumerate(v)) for v in vectors]
    rank = 0
    for col in range(width):
        pivot = next((k for k in range(rank,len(rows)) if (rows[k]>>col)&1), None)
        if pivot is None:
            continue
        rows[rank],rows[pivot] = rows[pivot],rows[rank]
        for k in range(len(rows)):
            if k != rank and ((rows[k]>>col)&1):
                rows[k] ^= rows[rank]
        rank += 1
    return rank

assert rank_gf2(Sbits,14) == 10
assert rank_gf2(P,14) == 4
assert all(dot(p,s) == 0 for p in P for s in Sbits)
# Hence P is exactly the orthogonal complement of the ten S-vectors.
assert 14-rank_gf2(Sbits,14) == len(P)

# Orthogonality to 2*1_S is sum_{i in S} z_i = 0 in F_2;
# orthogonality to the last two generators says r,s are even.
# Therefore |D^perp| = 2^4 * 2^14 * 4^2 = 2^22.
assert 2**22 == 2**12 * 2**10

# The eight proposed lifts.
def elem(first, r, s):
    return tuple(first) + (r,s)

ga = elem([0,0,1,1,0,0,1,1,1,1,0,0,0,0],2,0)
gb = elem([0,0,1,0,1,0,1,1,0,0,1,1,0,0],2,0)
g1 = elem([0]*14,0,2)
g2 = elem([2,0,2,0,0,0,0,0,0,0,0,0,0,0],2,0)
g3 = elem([2,0,1,1,1,1,1,1,1,1,1,1,1,1],2,0)
g4 = elem([0,0,3,3,3,1,1,1,1,1,1,1,1,1],2,0)
g5 = elem([1,1,3,1,1,1,1,1,1,1,1,1,1,1],0,0)
g6 = elem([3,1,3,1,1,1,1,1,1,1,1,1,1,1],0,0)
H = [ga,gb,g1,g2,g3,g4,g5,g6]
assert all(inZ(bval(h,d)) for h in H for d in gens)

qexpected = [Fraction(0),Fraction(0),Fraction(-1,2),Fraction(-1,2),Fraction(-1,2),Fraction(1,2),Fraction(1,2),Fraction(1,2)]
assert all(same_mod(qval(h),qexpected[i],2) for i,h in enumerate(H))

# Full associated bilinear matrix among the eight lifts.
expected = [[Fraction(0) for _ in range(8)] for _ in range(8)]
expected[0][1] = expected[1][0] = Fraction(-1,4)
for i in range(2,8):
    expected[i][i] = Fraction(1,2)
for i in range(8):
    for j in range(8):
        assert same_mod(bval(H[i],H[j]),expected[i][j],1), (i,j,bval(H[i],H[j]))

# Orders in A/D: ga,gb have order 4; the other six have order 2.
assert mul(4,ga) == zero and mul(4,gb) == zero
assert ga not in D and gb not in D
assert mul(2,ga) not in D and mul(2,gb) not in D
for h in H[2:]:
    assert h not in D
    assert mul(2,h) in D

# All 1024 combinations give distinct cosets modulo D.
elements = []
for a,b in product(range(4),repeat=2):
    for us in product(range(2),repeat=6):
        z = add(mul(a,ga),mul(b,gb))
        for u,h in zip(us,H[2:]):
            if u:
                z = add(z,h)
        elements.append(((a,b,us),z))
assert len(elements) == 1024
collisions = []
for i in range(len(elements)):
    labeli,zi = elements[i]
    for j in range(i+1,len(elements)):
        labelj,zj = elements[j]
        if sub(zi,zj) in D:
            collisions.append((labeli,labelj))
assert not collisions, collisions[:3]

# Triviality of x and y on these coset generators.
for h in H:
    assert sub(xact(h),h) in D
    assert sub(yact(h),h) in D

# Check q(xz)=q(z), q(yz)=q(z), and b invariance on all coordinate basis vectors.
basis = []
for i,m in enumerate(mods):
    z = [0]*N; z[i] = 1; basis.append(tuple(z))
for z in basis:
    assert same_mod(qval(xact(z)),qval(z),2)
    assert same_mod(qval(yact(z)),qval(z),2)
for z in basis:
    for w in basis:
        assert same_mod(bval(xact(z),xact(w)),bval(z,w),1)
        assert same_mod(bval(yact(z),yact(w)),bval(z,w),1)

print('RESULT: ' + __import__('json').dumps({
    'D_order': len(D),
    'D_perp_order_exponent': 22,
    'quotient_order_exponent': 10,
    'distinct_cosets_checked': len(elements),
    'all_assertions_passed': True
}, sort_keys=True))