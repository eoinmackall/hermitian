from fractions import Fraction
from itertools import combinations, product
import json

# Coordinates are (c,d,a_1,...,a_5,b_1,...,b_5,e,f).
ORDERS = (2,2) + (4,)*10 + (8,8)

def add(x,y):
    return tuple((u+v) % n for u,v,n in zip(x,y,ORDERS))

def Q(x):
    c,d = x[0],x[1]
    a = x[2:7]
    b = x[7:12]
    e,f = x[12],x[13]
    z = -Fraction(1,2)*sum(t*t for t in a)
    z -= Fraction(e*e,8)
    z -= Fraction(5,4)*(b[0]**2+b[1]**2)
    z -= Fraction(3,2)*b[2]**2
    z -= Fraction(1,4)*(b[3]**2+b[4]**2)
    z -= Fraction(1,2)*sum(u*v for u,v in zip(a,b))
    z -= Fraction(1,2)*b[2]*(b[0]+b[1])
    z -= c + Fraction(3,2)*d*d + c*d
    z -= Fraction(7,8)*f*f
    z += c*b[0]
    z += Fraction(d,2)*(2*b[0]+2*b[1]+3*b[2])
    z += Fraction(f,2)*(b[0]+b[1]+b[2])
    return z

def beta(x,y):
    z = (Q(add(x,y))-Q(x)-Q(y))/2
    floor = z.numerator//z.denominator
    return z-floor

def avec(J,I):
    x = [0]*14
    if 3 in I:
        x[0] = 1
    for j in range(1,6):
        if j in J:
            x[1+j] += 1
        if j in I:
            x[1+j] += 1
    for k in range(1,6):
        if k in I:
            x[6+k] += 2
    if 6 in J:
        x[12] = 2
    if I in (frozenset({1,2,3,4}),frozenset({1,2,3,5})):
        x[13] = 4
    return tuple(v % n for v,n in zip(x,ORDERS))

def key(p):
    J,I = p
    return (tuple(sorted(J)),tuple(sorted(I)))

def canon(T):
    return tuple(sorted((key(p) for p in T)))

count = 0
subsets = 0
for a,b,r in product(range(1,6), repeat=3):
    if len({a,b,r}) != 3:
        continue
    count += 1
    five = frozenset({1,2,3,4,5})
    Sa = five-{a}
    Sb = five-{b}
    C = (five-{a,r})|{6}
    D = (five-{b,r})|{6}
    F = frozenset({a,b,r,6})
    Js = [Sa,Sb,C,D,F]
    Is = [Sa,Sb]
    pairs = [(J,I) for J in Js for I in Is]
    assert len(set(pairs)) == 10
    A = {p:avec(*p) for p in pairs}
    B = {(p,q):beta(A[p],A[q]) for p,q in product(pairs,repeat=2)}
    T1 = [(Sa,Sa),(Sb,Sb),(C,Sb),(D,Sa)]
    T2 = [(Sb,Sa),(Sa,Sb),(C,Sa),(D,Sb)]
    expected = {canon(T1),canon(T2)}
    assert len(expected) == 2
    solutions = set()
    for T in combinations(pairs,4):
        subsets += 1
        if all(B[p,q] == 0 for p,q in product(T,repeat=2)):
            solutions.add(canon(T))
    assert solutions == expected, (a,b,r,solutions,expected)
    assert len(solutions) == 2

assert count == 60
assert subsets == 12600
print('RESULT: '+json.dumps({'ok':True,'ordered_triples_checked':count,'candidate_pairs_per_triple':10,'four_element_subsets_checked':subsets,'four_element_solutions_per_triple':2},sort_keys=True))