import json
from fractions import Fraction

# Coordinates are (a_1,...,a_14;b_1,b_2), with a mod 4 and b mod 8.
def canon(v):
    return tuple(v[i] % (4 if i < 14 else 8) for i in range(16))

def add(v,w):
    return canon(tuple((v[i]+w[i]) for i in range(16)))

def neg(v):
    return canon(tuple(-v[i] for i in range(16)))

def xact(v):
    # Apply x to the representative vector, then convert back to coordinates.
    w = [Fraction(0) for _ in range(16)]
    for i in range(14):
        w[i] = Fraction(v[i],4)
    for j in range(2):
        w[14+j] = Fraction(v[14+j],8)
    z = [Fraction(0) for _ in range(16)]
    # -I on coordinates 1..6
    for i in range(6):
        z[i] = -w[i]
    # Two J blocks on coordinates 7..10 and 11..14, using 1-based pairs.
    for start in (6,10):
        z[start] = -w[start+1]
        z[start+1] = w[start]
        z[start+2] = -w[start+3]
        z[start+3] = w[start+2]
    # +I on the last two coordinates
    z[14] = w[14]
    z[15] = w[15]
    out = [int(z[i]*4) % 4 for i in range(14)] + [int(z[i]*8) % 8 for i in range(14,16)]
    return canon(out)

def yact(v):
    w = [Fraction(0) for _ in range(16)]
    for i in range(14):
        w[i] = Fraction(v[i],4)
    for j in range(2):
        w[14+j] = Fraction(v[14+j],8)
    z = [Fraction(0) for _ in range(16)]
    # y signs: coordinates 1,2 negative; 3..10 positive; 11..16 negative.
    for i in range(16):
        sign = -1 if (i < 2 or i >= 10) else 1
        z[i] = sign*w[i]
    out = [int(z[i]*4) % 4 for i in range(14)] + [int(z[i]*8) % 8 for i in range(14,16)]
    return canon(out)

def g(word,v):
    # word is a list of 'x' or 'y'; apply right to left as matrices on columns.
    for c in reversed(word):
        v = xact(v) if c == 'x' else yact(v)
    return v

def qval(v):
    return -Fraction(sum(v[i]*v[i] for i in range(14)),4) - Fraction(sum(v[i]*v[i] for i in range(14,16)),8)

def vS(S):
    v = [0]*16
    for i in S:
        v[i-1] = 2
    return canon(v)

r = canon([0]*14+[4,4])
Kgens = [vS({1,2,3,4}),vS({3,4,5,6}),vS({7,8,9,10}),vS({9,10,11,12}),vS({11,12,13,14}),r,vS({1,2,7,8})]
v0 = canon([2,0,0,2,3,3,0,0,1,1,0,0,1,1,2,4])
# All words in x (order 4), y (order 2), and xy=yx.
words = [(a,b) for a in range(4) for b in range(2)]
def gword(ab,v):
    a,b = ab
    for _ in range(a):
        v = xact(v)
    if b:
        v = yact(v)
    return v
orbit = []
for ab in words:
    w = gword(ab,v0)
    if w not in orbit:
        orbit.append(w)

gens = Kgens + orbit
H = {canon([0]*16)}
changed = True
while changed:
    changed = False
    for h in list(H):
        for ggen in gens:
            s = add(h,ggen)
            if s not in H:
                H.add(s)
                changed = True

orderOK = len(H) == 2**10
qzero = all(qval(h).denominator == 1 and qval(h).numerator % 2 == 0 for h in H)
# Check K is pointwise G-fixed and q-isotropic, and group closure/inverses.
K = {canon([0]*16)}
changed = True
while changed:
    changed = False
    for h in list(K):
        for ggen in Kgens:
            s = add(h,ggen)
            if s not in K:
                K.add(s); changed = True
Kfixed = all(xact(k) == k and yact(k) == k for k in K)
Korder = len(K)
Kisotropic = all(qval(k).denominator == 1 and qval(k).numerator % 2 == 0 for k in K)
# Verify generated set is closed under addition and negation (not merely a spanning list).
closed = all(add(h,k) in H for h in H for k in H)
inverses = all(neg(h) in H for h in H)
# Check asserted q vanishing directly, including all elements, not only generators.
maxden = max(qval(h).denominator for h in H)
qsample = [str(qval(h)) for h in list(sorted(H))[:5]]
result = {
    'order': len(H),
    'expected_order': 2**10,
    'K_order': Korder,
    'orbit_size': len(orbit),
    'qzero_on_H': qzero,
    'K_fixed_by_G': Kfixed,
    'K_q_isotropic': Kisotropic,
    'closed_under_addition': closed,
    'closed_under_negation': inverses,
    '_q_denominator_max': maxden,
    'qzero': orderOK and qzero and closed and inverses and Kfixed and Kisotropic and Korder == 2**7,
    'qsample': qsample,
}
assert orderOK
assert qzero
assert Kfixed and Kisotropic and Korder == 2**7
assert closed and inverses
assert result['qzero']
print('RESULT: ' + json.dumps(result, sort_keys=True))