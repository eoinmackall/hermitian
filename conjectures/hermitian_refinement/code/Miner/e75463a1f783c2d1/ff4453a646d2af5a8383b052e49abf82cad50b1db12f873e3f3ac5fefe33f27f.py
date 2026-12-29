import itertools
import json
import math
import sympy as sp

# All lattice computations below are exact; all functional computations are mod 2.

def parity(x):
    return x & 1

# Bases d_1,...,d_6 of D_6 and a_1,...,a_7 of A_7.
D = []
for i in range(5):
    v = [0] * 6
    v[i] += 1
    v[i+1] += 1
    D.append(v)
v = [0] * 6
v[4], v[5] = 1, -1
D.append(v)
BD = sp.Matrix(D).T
assert BD.det() == -2
assert all(sum(v) % 2 == 0 for v in D)

A = []
for i in range(7):
    v = [0] * 8
    v[i], v[i+1] = 1, -1
    A.append(v)
BA = sp.Matrix(A).T
assert BA.rank() == 7

def Dcoords(v):
    c = BD.LUsolve(sp.Matrix(v))
    assert all(x.is_integer for x in c)
    return tuple(int(x) for x in c)

def Acoords(v):
    c = BA.LUsolve(sp.Matrix(v))
    assert all(x.is_integer for x in c)
    return tuple(int(x) for x in c)

def xD(v):
    return (v[1], -v[0], v[3], -v[2], v[5], -v[4])

# Coordinates of x(d_j), reduced modulo 2.  Column j is the j-th column.
Xcols = []
for v in D:
    c = Dcoords(xD(v))
    Xcols.append(sum((x & 1) << i for i, x in enumerate(c)))
assert Xcols == [49, 55, 52, 44, 32, 16]
# Equivalently, modulo 2T:
# x(d1)=d1+d5+d6, x(d2)=d1+d2+d3+d5+d6,
# x(d3)=d3+d5+d6, x(d4)=d3+d4+d6, x(d5)=d6, x(d6)=d5.

# Brute-force the fixed scalar functionals on D6.  A vector h gives values
# h_i=f(d_i); fixedness says h(x(d_j))=h(d_j) for every j.
fixed = []
for h in range(1 << 6):
    ok = True
    for j in range(6):
        left = 0
        for i in range(6):
            if (Xcols[j] >> i) & 1:
                left ^= (h >> i) & 1
        if left != ((h >> j) & 1):
            ok = False
            break
    if ok:
        fixed.append(h)
expected_fixed = set()
for a, b, c in itertools.product([0, 1], repeat=3):
    h = a | (b << 1) | (a << 2) | (c << 3) | (a << 4) | (a << 5)
    expected_fixed.add(h)
assert set(fixed) == expected_fixed
assert len(fixed) == 8

# On a general fixed functional h=(a,b,a,c,a,a), a root with coordinates
# c_1,...,c_6 evaluates to (c1+c3+c5+c6)a+c2*b+c4*c (mod 2).
def root_eval_form(v):
    c = Dcoords(v)
    return ((c[0] + c[2] + c[4] + c[5]) & 1, c[1] & 1, c[3] & 1)

# Exhaustively check all 60 D6 roots against the table used in the proof.
table_pairs = {
    (1,0,0): [(1,2),(3,4),(5,6)],
    (0,1,0): [(1,4),(2,3)],
    (1,1,0): [(1,3),(2,4)],
    (0,0,1): [(3,6),(4,5)],
    (1,0,1): [(3,5),(4,6)],
    (0,1,1): [(1,5),(2,6)],
    (1,1,1): [(1,6),(2,5)],
}
computed = {form: [] for form in table_pairs}
all_D_roots = []
for i, j in itertools.combinations(range(6), 2):
    for si, sj in itertools.product([1, -1], repeat=2):
        v = [0] * 6
        v[i], v[j] = si, sj
        all_D_roots.append(v)
        form = root_eval_form(v)
        computed[form].append((i+1, j+1))
assert len(all_D_roots) == 60
assert set(computed) == set(table_pairs)
for form in table_pairs:
    # Each listed pair occurs for all four independent sign choices.
    assert sorted(computed[form]) == sorted(table_pairs[form] * 4)
assert {form for form in computed} == {form for form in itertools.product([0,1], repeat=3) if form != (0,0,0)}

# D6 part: enumerate ordered triples V_1,V_2,V_3 in F_2^3.  The table says
# that every nonzero linear form L must be nonzero on at least one V_k.
def dot_parity(x, y):
    return (x & y).bit_count() & 1

D_valid = 0
for V in itertools.product(range(8), repeat=3):
    valid = True
    for L in range(1, 8):
        if not any(dot_parity(L, v) for v in V):
            valid = False
            break
    if valid:
        # Equivalently, V_1,V_2,V_3 are an ordered basis.
        assert len({0, V[0], V[1], V[2], V[0]^V[1], V[0]^V[2], V[1]^V[2], V[0]^V[1]^V[2]}) == 8
        D_valid += 1
assert D_valid == 7 * 6 * 4 == 168

# A7 roots are precisely e_p-e_q.  In the basis a_i=e_i-e_{i+1}, for p<q
# their coordinates are the interval vector 1,...,1,0 (from p to q-1).
all_A_roots = []
for p, q in itertools.permutations(range(8), 2):
    v = [0] * 8
    v[p], v[q] = 1, -1
    all_A_roots.append(v)
    c = Acoords(v)
    if p < q:
        expected = tuple(1 if p <= i < q else 0 for i in range(7))
    else:
        expected = tuple(-1 if q <= i < p else 0 for i in range(7))
    assert c == expected
assert len(all_A_roots) == 56

# For an ordered triple of scalar A-functionals, let R_i in F_2^3 be the
# triple of values on a_i.  With P_0=0 and P_i=P_{i-1}+R_i, the image of
# e_p-e_q (p<q) is P_{q-1}+P_{p-1}.  Thus validity is exactly pairwise
# distinctness of P_0,...,P_7.  Enumerate all 8^7 triples and check this.
A_valid = 0
for R in itertools.product(range(8), repeat=7):
    P = [0]
    for r in R:
        P.append(P[-1] ^ r)
    if len(set(P)) == 8:
        A_valid += 1
assert A_valid == math.factorial(7) == 5040
# Since P_0=0, these are precisely the 7! orders of the seven nonzero vectors.

total = D_valid * A_valid
assert total == 846720
print('RESULT: ' + json.dumps({'D_fixed_functionals': len(fixed), 'D_valid': D_valid, 'A_valid': A_valid, 'total': total}, sort_keys=True))