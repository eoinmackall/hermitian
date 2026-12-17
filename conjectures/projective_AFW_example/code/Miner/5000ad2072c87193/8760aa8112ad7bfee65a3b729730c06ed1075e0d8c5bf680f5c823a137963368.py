import json, itertools

G = [[4,6,0,0],
     [6,4,6,4],
     [0,6,4,0],
     [0,4,0,0]]
f = [4,-2,2,-3]

def matvec(M,x):
    return [sum(M[i][j]*x[j] for j in range(4)) for i in range(4)]

def dot(x,y):
    # x^T G y
    Gy = matvec(G,y)
    return sum(x[i]*Gy[i] for i in range(4))

# (i) symmetry check, entrywise
for i in range(4):
    for j in range(4):
        assert G[i][j] == G[j][i], (i,j)

# bilinearity sanity: check dot equals sum_{i,j} x_i y_j G_ij  on a few vectors
def dot_expand(x,y):
    return sum(x[i]*y[j]*G[i][j] for i in range(4) for j in range(4))
rng = range(-2,3)
for x in itertools.product(rng,repeat=4):
    for y in itertools.product(rng,repeat=4):
        assert dot(list(x),list(y)) == dot_expand(list(x),list(y))
        assert dot(list(x),list(y)) == dot(list(y),list(x))

# (ii) Gf
Gf = matvec(G,f)
assert Gf == [4,16,-4,-8], Gf

# (iii) e1 . f = 4
e1 = [1,0,0,0]
assert dot(e1,f) == 4
# and check the linear-form formula v.f = 4a+16b-4c-8d for all small v
for v in itertools.product(range(-3,4),repeat=4):
    assert dot(list(v),f) == 4*v[0]+16*v[1]-4*v[2]-8*v[3]

# (iv) membership criterion for 2*Lambda + Z e2  (brute force over generator combos)
gens = [[2,0,0,0],[0,1,0,0],[0,0,2,0],[0,0,0,2]]
R = range(-4,5)
sub = set()
for c in itertools.product(R,repeat=4):
    vec = tuple(sum(c[k]*gens[k][i] for k in range(4)) for i in range(4))
    sub.add(vec)
def criterion(y):
    return (y[0] % 2 == 0) and (y[2] % 2 == 0) and (y[3] % 2 == 0)
# every generated vector satisfies criterion
for y in sub:
    assert criterion(y)
# every vector in the test box satisfying criterion is generated
for y in itertools.product(R,repeat=4):
    if criterion(y):
        assert y in sub, y
# criterion is invariant under adding multiples of e2 (unconstrained 2nd coord)
for y in itertools.product(R,repeat=4):
    assert criterion(y) == criterion((y[0], y[1]+3, y[2], y[3]))

# (v) enumerate solutions of v.f = 4 in box [-3,3]^4
sols = [v for v in itertools.product(range(-3,4),repeat=4) if dot(list(v),f) == 4]
assert len(sols) > 0
n_out = 0
for v in sols:
    assert (v[0] - v[2]) % 2 == 1        # a - c odd  <=> at least one of a,c,d odd below
    assert not criterion(v)
    assert (v[0] % 2, v[2] % 2) in [(0,1),(1,0)]
n_out = len(sols)

# explicit witness
v = e1
witness_ok = (dot(v,f) == 4) and (not criterion(v))
assert witness_ok

# also: is e1 - f in the sublattice / extra sanity that sublattice is proper
assert (0,0,0,0) in sub
assert (1,0,0,0) not in sub
assert (0,1,0,0) in sub
assert (0,0,2,0) in sub
assert (0,0,1,0) not in sub

result = {
  "G_symmetric": True,
  "Gf": Gf,
  "v": v,
  "v_dot_f": dot(v,f),
  "v_in_sublattice": criterion(v),
  "n_solutions_box": len(sols),
  "n_outside_sublattice": n_out,
  "all_solutions_outside": all((not criterion(s)) for s in sols),
  "membership_criterion_verified": True,
}
print("RESULT: " + json.dumps(result, sort_keys=True))
