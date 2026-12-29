import json
from itertools import combinations

# B[2] coordinates: H1,...,H5, 2C, 4C', 2X1,...,2X5, D1,D2.
def e(i):
    return 1 << i
H = [e(i) for i in range(5)]
t, u = e(5), e(6)
X = [e(7+i) for i in range(5)]
D = e(12)

def add(xs):
    ans = 0
    for x in xs:
        ans ^= x
    return ans

def rank2(vectors):
    pivots = {}
    for v in vectors:
        x = v
        while x:
            p = x.bit_length() - 1
            if p in pivots:
                x ^= pivots[p]
            else:
                pivots[p] = x
                break
    return len(pivots)

Js = list(combinations(range(6), 4))
Is = list(combinations(range(5), 4))
special = {(0,1,2,3), (0,1,2,4)}

def avec(J):
    ans = add(H[j] for j in J if j != 5)
    return ans ^ (t if 5 in J else 0)

def cvec(I):
    ans = add(H[i] for i in I) ^ add(X[i] for i in I)
    if I in special:
        ans ^= u
    if 2 in I:
        ans ^= D
    return ans

A = [avec(J) for J in Js]
C = [cvec(I) for I in Is]
Dvec = [a ^ c for a in A for c in C]
assert (len(A), len(C), len(Dvec)) == (15, 5, 75)

# Structural calculation: A=E+<b0>, dim E=4, and b0 has a 2C coordinate.
E = [H[0] ^ H[i] for i in range(1,5)]
b0 = H[2] ^ H[3] ^ H[4] ^ t
assert rank2(E) == 4
assert rank2(E + A) == 5
assert rank2(E + [b0]) == 5
assert all(rank2(E + [b0, v]) == 5 for v in A)
assert rank2(A) == 5

# After quotienting by A, c(I_m) is y_m in span(X1,...,X5,u,D).
def yvec(m):
    I = tuple(i for i in range(5) if i != m)
    ans = add(X[i] for i in I)
    if I in special:
        ans ^= u
    if 2 in I:
        ans ^= D
    return ans
Y = [yvec(m) for m in range(5)]
assert add(Y) == 0
assert rank2(Y[:4]) == 4
assert rank2(Y) == 4
assert rank2(A + C) == rank2(A + Y) == 9
assert rank2(A + C + Dvec) == 9

print("RESULT: " + json.dumps({
    "B2_dimension": 14,
    "rank_a": rank2(A),
    "rank_c": rank2(C),
    "rank_y": rank2(Y),
    "rank_all_95_vectors": rank2(A + C + Dvec)
}, sort_keys=True))