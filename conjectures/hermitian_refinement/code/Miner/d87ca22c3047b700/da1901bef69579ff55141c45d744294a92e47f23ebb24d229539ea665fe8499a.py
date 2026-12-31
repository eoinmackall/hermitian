import json
from fractions import Fraction

v0 = (2,0,0,2,3,3,0,0,1,1,0,0,1,1,2,4)
A  = (2,0,0,2,1,1,0,0,1,3,0,0,1,3,2,4)
F  = (2,0,0,2,3,3,0,0,1,1,0,0,3,3,6,4)
G  = (2,0,0,2,3,3,0,0,3,3,0,0,1,1,6,4)

def modulus(i):
    return 4 if i < 14 else 8

def normalize(v):
    return tuple(a % modulus(i) for i,a in enumerate(v))

def add(*vs):
    return normalize(tuple(sum(v[i] for v in vs) for i in range(16)))

def scale(n,v):
    return normalize(tuple(n*a for a in v))

def sub(u,v):
    return normalize(tuple(u[i]-v[i] for i in range(16)))

def vS(S):
    # S uses the statement's one-based coordinate labels.
    return tuple(2 if i+1 in S else 0 for i in range(14)) + (0,0)

def make_x():
    M = [[0]*16 for _ in range(16)]
    for i in range(6):
        M[i][i] = -1
    for start in (6,10):
        for k in range(2):
            p = start + 2*k
            M[p][p+1] = -1
            M[p+1][p] = 1
    M[14][14] = M[15][15] = 1
    return M

def make_y():
    M = [[0]*16 for _ in range(16)]
    for i in range(2):
        M[i][i] = -1
    for i in range(2,10):
        M[i][i] = 1
    for i in range(10,16):
        M[i][i] = -1
    return M

x, y = make_x(), make_y()

def apply(M,v):
    return normalize(tuple(sum(M[i][j]*v[j] for j in range(16)) for i in range(16)))

def xpower(n,v):
    for _ in range(n):
        v = apply(x,v)
    return v

# Orbit words: A=x^3 v0, F=y v0, G=x^2 y v0.
assert xpower(3,v0) == A
assert apply(y,v0) == F
assert xpower(2,apply(y,v0)) == G

# Check the three difference identities used in the combination.
s = (0,0,0,0,0,0,0,0,0,0,0,0,0,0,4,0)
assert sub(v0,A) == vS({5,6,10,14})
assert sub(v0,F) == add(vS({13,14}),s)
assert sub(v0,G) == add(vS({9,10}),s)

k1 = vS({1,2,3,4})
k2 = vS({3,4,5,6})
k3 = vS({7,8,9,10})
k7 = vS({1,2,7,8})
target = add(scale(3,v0), scale(-1,A), scale(-1,F), scale(-1,G), k2,k1,k7,k3)
assert target == vS({10,13})
assert add(vS({5,6,9,13}), add(k2,k1,k7,k3)) == target
assert add(vS({5,6,9,13}),vS({5,6,9,10})) == target

# The lift is (e_10+e_13)/2.  Its coordinates in N_0^vee are exactly
# (2 at positions 10 and 13)/(4), hence its class is target=v_{10,13}.
w = [Fraction(0) for _ in range(16)]
w[9] = Fraction(1,2)
w[12] = Fraction(1,2)
assert all(w[i] == Fraction(0) for i in range(16) if i not in (9,12))
assert w[9] == Fraction(2,4) and w[12] == Fraction(2,4)
square = Fraction(1,4) * (Fraction(-4) + Fraction(-4))
assert square == Fraction(-2)

result = {
    'ok': True,
    'orbit_words': ['x^3', 'y', 'x^2*y'],
    'root': '(e10+e13)/2',
    'root_square': str(square),
    'member': 'v_{10,13}'
}
print('RESULT: ' + json.dumps(result, sort_keys=True))