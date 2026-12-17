import json, itertools
from sage.all import *

G = Matrix(ZZ, [[4,6,0,0],
                [6,4,6,4],
                [0,6,4,0],
                [0,4,0,0]])
assert G == G.transpose()

std = [vector(ZZ, [1 if j==i else 0 for j in range(4)]) for i in range(4)]
e1,e2,e3,e4 = std
f = 4*e1 - 2*e2 + 2*e3 - 3*e4
h = e2
g = e1 - e3 + f
assert list(f) == [4,-2,2,-3]
assert list(h) == [0,1,0,0]
assert list(g) == [5,-2,1,-3]

def dot(u,v): return ZZ((u*G)*v)

res = {}
res['detG'] = int(G.det())
res['hh'] = int(dot(h,h)); res['gg'] = int(dot(g,g)); res['hg'] = int(dot(h,g))
res['gramdet_hg'] = int(dot(h,h)*dot(g,g) - dot(h,g)^2)
res['gf'] = int(dot(g,f)); res['gf_mod16'] = int(dot(g,f) % 16)
res['ff'] = int(dot(f,f)); res['hf'] = int(dot(h,f))
res['Gf'] = [int(x) for x in (G*f)]

assert res['hh'] == 4 and res['gg'] == 24 and res['hg'] == 16
assert res['gramdet_hg'] == -160 and res['gf_mod16'] == 8

# ---------- saturation of Z h + Z g in Lambda = Z^4 ----------
M = Matrix(ZZ, [list(h), list(g)]).transpose()      # 4x2, columns h and g
assert M.nrows() == 4 and M.ncols() == 2 and M.rank() == 2
assert list(M.column(0)) == list(h) and list(M.column(1)) == list(g)
minors = sorted(int(Matrix(ZZ, [[M[r,0], M[r,1]] for r in rows]).det())
                for rows in itertools.combinations(range(4),2))
gce = int(gcd([int(M[i,j]) for i in range(4) for j in range(2)]))
gcdm = int(gcd(minors))
res['2x2_minors'] = minors; res['gcd_entries'] = gce; res['gcd_2x2_minors'] = gcdm
res['elementary_divisors'] = [int(x) for x in M.elementary_divisors()]
# invariant factors d1 = Delta_1, d2 = Delta_2/Delta_1 ; quotient = Z^2 + Z/d1 + Z/d2
assert gce == 1 and gcdm == 1 and res['elementary_divisors'] == [1,1,0,0]

# quotient module: trivial torsion subgroup
L = ZZ^4
Ssub = L.submodule([L(list(h)), L(list(g))])
Q = L.quotient(Ssub)
inv = [int(x) for x in Q.invariants()]
res['quotient_invariants'] = inv
assert sorted(abs(t) for t in inv if abs(t) not in (0,1)) == [] , inv
assert sum(1 for t in inv if t == 0) == 2, inv

# constructive saturation: h,g extend to a Z-basis of Z^4
rng = range(-6,7)
cands = [vector(ZZ, t) for t in itertools.product(rng, repeat=4)]
found = None
for a in cands:
    for b in cands:
        U = Matrix(ZZ, 4, 4, [list(h), list(g), list(a), list(b)])
        if abs(int(U.det())) == 1:
            found = (list(a), list(b), int(U.det())); break
    if found: break
assert found is not None
res['completion'] = [[int(t) for t in found[0]], [int(t) for t in found[1]], int(found[2])]
U = Matrix(ZZ, 4, 4, [list(h), list(g), found[0], found[1]])
assert U in GL(4, ZZ) or abs(int(U.det())) == 1

# brute-force saturation test: k*x in Zh+Zg  =>  x in Zh+Zg   (x in box, 1<=k<=8)
MQ = M.change_ring(QQ)
def in_span(v):
    try: a = MQ.solve_right(v)
    except Exception: return False
    return all(a[i] in ZZ for i in range(2))
viol = []; tested = 0
for k in range(1,9):
    for x in itertools.product(range(-4,5), repeat=4):
        xv = vector(ZZ,x); tested += 1
        if in_span(k*xv) and not in_span(xv): viol.append((k,list(x)))
res['box_tested'] = int(tested); res['violations_found'] = int(len(viol)); res['first_violations'] = [[int(k), [int(t) for t in x]] for (k,x) in viol[:5]]
assert not viol

print("RESULT: " + json.dumps(res, sort_keys=True))
