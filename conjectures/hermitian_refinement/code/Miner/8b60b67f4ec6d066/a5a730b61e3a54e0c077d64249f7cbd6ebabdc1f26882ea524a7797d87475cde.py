import itertools, json

# Coordinates are encoded by (j,k), with j=1,...,6 and k=0,1,2,3.
def form(*coords):
    return frozenset(coords)

def parity_sum(terms, pred=lambda j,k: True):
    # F_2 value: parity of the number of selected coordinates satisfying pred.
    return sum(1 for (j,k) in terms if pred(j,k)) % 2

def phi(terms):
    terms = set(terms)
    block = [sum(1 for (j,k) in terms if j == r) % 2 for r in range(1,7)]
    even2 = sum(1 for (j,k) in terms if j == 2 and k % 2 == 0) % 2
    even6 = sum(1 for (j,k) in terms if j == 6 and k % 2 == 0) % 2
    return tuple(block + [even2, even6])

s1 = form(*((1,k) for k in range(4)))
C = form((1,1),(3,1),(4,1),(5,1),(6,1),(6,3))
D = form((2,1),(3,1),(4,1),(4,3),(5,3),(6,1))
E = s1 | form((3,1),(4,1),(4,2),(5,0),(6,1),(6,2))
G = form((2,1),(2,2),(3,1),(3,2),(5,2),(5,3),(6,1),(6,2))
J = form((3,1),(3,2),(5,1),(5,2),(6,1),(6,3))
U = form((2,1),(2,3),(6,1),(6,3))
W = form((1,1),(1,2),(3,1),(3,2),(3,3),(5,1),(6,1),(6,2))

PC, PD, PE, PG, PJ, PU, PW = map(phi, (C,D,E,G,J,U,W))
expected = {
    'C': (1,0,1,1,1,0,0,0),
    'D': (0,1,1,0,1,1,0,0),
    'E': (0,0,1,0,1,0,0,1),
    'G': (0,0,0,0,0,0,1,1),
    'J': (0,0,0,0,0,0,0,0),
    'U': (0,0,0,0,0,0,0,0),
    'W': (0,0,1,0,1,0,0,1),
}
actual = {'C':PC,'D':PD,'E':PE,'G':PG,'J':PJ,'U':PU,'W':PW}
assert actual == expected, (actual, expected)

def add(*vectors):
    return tuple(sum(v[i] for v in vectors) % 2 for i in range(8))

def scale(a,v):
    return tuple(a*x % 2 for x in v)

solutions = []
for s,t,delta in itertools.product(range(2), repeat=3):
    eq1 = add(PU, scale(s,PC), scale(t,PE))
    eq2 = add(PW, scale(s,PJ), scale(t,PG), scale(delta,PD))
    if eq1 == (0,)*8 and eq2 == (0,)*8:
        solutions.append((s,t,delta))
assert solutions == [], solutions
# The contradiction after the first equation: C and E are linearly independent,
# so s=t=0; then neither delta=0 nor delta=1 satisfies the second equation.
assert PC[0] == 1 and PE[0] == 0 and PC[7] == 0 and PE[7] == 1
assert PW != (0,)*8 and PW != PD
result = {'vectors': actual, 'solutions': solutions}
print(json.dumps(result, sort_keys=True))
print('RESULT: ' + json.dumps(result, sort_keys=True))