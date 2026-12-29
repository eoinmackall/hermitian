import itertools, json

# Exact finite checks for the explicit subgroup in the proof.
s = (1,1,1,1,1,1,1,1,1,1,1,1,1,1)
p = (1,1,0,0,0,0,1,1,1,1,0,0,0,0)
r = (1,0,1,0,0,0,1,1,0,0,1,1,0,0)
gens = [s,p,r]

def add(u,v):
    return tuple((x+y)%2 for x,y in zip(u,v))

def dot(u,v):
    return sum(x*y for x,y in zip(u,v))%2

W = set()
for coeff in itertools.product([0,1], repeat=3):
    v = (0,)*14
    for c,g in zip(coeff,gens):
        if c:
            v = add(v,g)
    W.add(v)
assert len(W) == 8
Delta0 = {v for v in itertools.product([0,1], repeat=14)
          if all(dot(v,g)==0 for g in gens)}
assert len(Delta0) == 2**11
# Double dual and intersection with the radical.
assert W == {v for v in itertools.product([0,1], repeat=14)
             if all(dot(v,d)==0 for d in Delta0)}
assert W & Delta0 == {(0,)*14, s}
gram = [[dot(u,v) for v in gens] for u in gens]
assert gram == [[0,0,0],[0,0,1],[0,1,0]]

# The 14 coordinates of A[2] are represented by bits gamma; b=(4 epsilon,0).
D = set()
for gamma in Delta0:
    for eps in [0,1]:
        a = tuple(2*x for x in gamma)
        D.add((a,(4*eps,0)))
assert len(D) == 2**12
# Exact q-values: q=-sum(gamma)-2 epsilon modulo 2Z.
for gamma in Delta0:
    assert sum(gamma)%2 == 0
for gamma in Delta0:
    for eps in [0,1]:
        q2 = (-sum(gamma)-2*eps) % 2
        assert q2 == 0

pairs = [(6,7),(8,9),(10,11),(12,13)]  # zero-based pairs (7,8),...,(13,14)
P = []
for i,j in pairs:
    e = [0]*14
    e[i] = e[j] = 1
    P.append(tuple(e))
assert all(v in Delta0 for v in P)
assert all(u[i] == u[j] for u in W for i,j in pairs)

def V(alpha):
    out = [0]*14
    out[:6] = list(alpha[:6])
    for i,j in pairs:
        assert alpha[i] == alpha[j]
        out[i] = alpha[i]
    return tuple(out)

# Check the displayed images and their membership in Delta0.
expected = [
    {0,1,2,3,4,5,6,8,10,12},
    {0,1,6,8},
    {0,2,6,10},
]
for g, support in zip(gens,expected):
    assert {i for i,x in enumerate(V(g)) if x} == support
    assert V(g) in Delta0
assert all(V(alpha) in Delta0 for alpha in W)

# Verify the coordinate formula for (x-1)z for every alpha in W and every lift.
# a_i = alpha_i + 2 t_i, with bits alpha_i,t_i.
for alpha in W:
    for bits in itertools.product([0,1], repeat=14):
        a = tuple(alpha[i] + 2*bits[i] for i in range(14))
        # x on first six coordinates is negation; on each pair (u,v) it is (-v,u).
        xa = [-a[i] for i in range(6)]
        for i,j in pairs:
            u,v = a[i],a[j]
            xa.extend([(-v)%4, u%4])
        diff = tuple((xa[i]-a[i])%4 for i in range(14))
        assert all(x == 0 or x == 2 for x in diff)
        gamma_out = tuple(x//2 for x in diff)
        h = [ (bits[i]+bits[j])%2 for i,j in pairs ]
        gamma_formula = list(V(alpha))
        for hk,Pk in zip(h,P):
            if hk:
                gamma_formula = list(add(tuple(gamma_formula),Pk))
        assert gamma_out == tuple(gamma_formula)
        assert gamma_out in Delta0

# Count K_2 and K_4. For fixed alpha in W and fixed even b1, each of the
# 2^14 lifts has the same membership behaviour in K_n.
count2 = 0
count4 = 0
for alpha in W:
    for b1 in [0,2,4,6]:
        for b2 in range(8):
            # 2z has a-pattern alpha and b=(2b1,2b2).
            inD2 = (alpha in Delta0 and (2*b2)%8 == 0)
            # 4z is zero for even b2 and (0;0,4) for odd b2.
            inD4 = (b2%2 == 0)
            if inD2:
                count2 += 2**14
            if inD4:
                count4 += 2**14
assert count2 == 2**18, count2
assert count4 == 2**21, count4
result = {
    'W_dim': 3,
    'Delta0_dim': 11,
    '|D|': len(D),
    '|K_2|': count2,
    '|K_4|': count4,
    'gram': gram,
    'checks': 'all exact finite assertions passed'
}
print('RESULT: ' + json.dumps(result, sort_keys=True))