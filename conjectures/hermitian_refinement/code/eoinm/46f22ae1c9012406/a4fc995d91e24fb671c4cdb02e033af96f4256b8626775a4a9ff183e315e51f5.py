import json
from itertools import product
from fractions import Fraction

# KU^0((P^1)^3) = Z[e1,e2,e3]/(e1^2,e2^2,e3^2); basis is squarefree monomials.
BASIS = []
for mask in range(8):
    m = []
    for i in range(3):
        if mask >> i & 1:
            m.append(i+1)
    BASIS.append(tuple(m))
BASIS.sort(key=lambda t: (len(t), t))
IDX = {b:i for i,b in enumerate(BASIS)}

def one():
    v = [0]*8; v[IDX[()]] = 1; return v

def mul(x, y):
    r = [0]*8
    for i,a in enumerate(x):
        if a == 0: continue
        for j,b in enumerate(y):
            if b == 0: continue
            s = set(BASIS[i]) | set(BASIS[j])
            if len(s) != len(BASIS[i]) + len(BASIS[j]):
                continue  # some e_k^2 = 0
            key = tuple(sorted(s))
            r[IDX[key]] += a*b
    return r

def add(x, y, c=1):
    return [a + c*b for a,b in zip(x,y)]

def linebundle(a,b,c):
    # [O(a,b,c)] = (1+e1)^a (1+e2)^b (1+e3)^c ; (1+e)^n = 1 + n e
    r = one()
    for coef, idx in ((a,1),(b,2),(c,3)):
        t = one()
        e = [0]*8; e[IDX[(idx,)]] = 1
        t = add(t, e, coef)
        r = mul(r, t)
    return r

def k(a,b,c):
    return add(linebundle(a,b,c), linebundle(2-a,-b,-c))

# claimed closed form: 2 + 2 e1 + 2b(a-1) e1e2 + 2c(a-1) e1e3 + 2bc(e2e3 + e1e2e3)
def k_claimed(a,b,c):
    r = [0]*8
    r[IDX[()]] = 2
    r[IDX[(1,)]] = 2
    r[IDX[(1,2)]] = 2*b*(a-1)
    r[IDX[(1,3)]] = 2*c*(a-1)
    r[IDX[(2,3)]] = 2*b*c
    r[IDX[(1,2,3)]] = 2*b*c
    return r

for trip in product(range(-6,7), repeat=3):
    a,b,c = trip
    assert k(a,b,c) == k_claimed(a,b,c), (trip, k(a,b,c), k_claimed(a,b,c))

V = add(k(0,1,1), k(1,0,0), -1)   # V = 2k(0,1,1) - k(1,0,0)
V = add(V, k(0,1,1))
Vclaim = [0]*8
Vclaim[IDX[()]] = 2
Vclaim[IDX[(1,)]] = 2
Vclaim[IDX[(1,2)]] = -4
Vclaim[IDX[(1,3)]] = -4
Vclaim[IDX[(2,3)]] = 4
Vclaim[IDX[(1,2,3)]] = 4
assert V == Vclaim, (V, Vclaim)

# rank = coefficient of 1  ( augmentation / restriction to a point)
assert V[IDX[()]] == 2
assert k(0,1,1)[IDX[()]] == 2 and k(1,0,0)[IDX[()]] == 2

# no (a,b,c) in a wide range with k(a,b,c) == V
sol = [t for t in product(range(-20,21), repeat=3) if k(*t) == V]
# Diophantine check over all integers: b(a-1)=-2, c(a-1)=-2, bc=2  => 2(a-1)^2 = 4
found = [t for t in product(range(-200,201), repeat=3)
         if t[1]*(t[0]-1) == -2 and t[2]*(t[0]-1) == -2 and t[1]*t[2] == 2]
RESULT = json.dumps({"basis": [list(b) for b in BASIS],
                     "V": [V[IDX[b]] for b in BASIS],
                     "rankV": V[IDX[()]],
                     "closed_form_ok": True,
                     "solutions_range41": sol,
                     "diophantine_solutions_range401": found,
                     "a_minus_1_squared_would_be": 2})
print("RESULT: " + RESULT)
