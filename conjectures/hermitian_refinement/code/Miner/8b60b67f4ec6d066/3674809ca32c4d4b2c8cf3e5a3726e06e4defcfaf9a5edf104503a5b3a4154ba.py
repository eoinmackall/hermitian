import itertools, json

# B=A/U in coordinates (D1,D2,H1,...,H5,X1,...,X5,C,C').
# Their orders in B are (2,2,2,2,2,2,4,4,4,4,4,4,4,8).
moduli = (2,2) + (2,)*5 + (4,)*5 + (4,8)
D1,D2 = 0,1
H = {i: 1+i for i in range(1,6)}
X = {i: 6+i for i in range(1,6)}
C,Cp = 12,13
zero = (0,)*len(moduli)

def add(x,y):
    return tuple((a+b) % m for a,b,m in zip(x,y,moduli))

def t(J,I):
    v = [0]*len(moduli)
    for j in J:
        if j <= 5:
            v[H[j]] = (v[H[j]] + 1) % 2
    if 6 in J:
        v[C] = (v[C] + 2) % 4
    for k in I:
        v[H[k]] = (v[H[k]] + 1) % 2
        v[X[k]] = (v[X[k]] + 2) % 4
    if set(I) in ({1,2,3,4},{1,2,3,5}):
        v[Cp] = (v[Cp] + 4) % 8
    if 3 in I:
        v[D1] = (v[D1] + 1) % 2
    return tuple(v)

def subgroup_of_involutions(gens):
    # In an elementary abelian 2-group, precisely the subset sums are generated.
    for g in gens:
        assert add(g,g) == zero
    ans = set()
    for mask in range(1 << len(gens)):
        x = zero
        for i,g in enumerate(gens):
            if mask & (1 << i):
                x = add(x,g)
        ans.add(x)
    return ans

five = set(range(1,6))
Dgens = [t(set(I),set(I)) for I in itertools.combinations(range(1,6),4)]
D = subgroup_of_involutions(Dgens)
assert len(D) == 16
cases = []
for mlist in itertools.combinations(range(1,6),3):
    M = set(mlist)
    Kgens = [t(five-{b},five-{a}) for a in mlist for b in mlist]
    Egens = [t(five-{a},five-{a}) for a in mlist]
    K = subgroup_of_involutions(Kgens)
    E = subgroup_of_involutions(Egens)
    assert len(K) == 32 and len(E) == 8
    assert E <= (K & D)
    assert K & D == E
    cases.append({'M':mlist,'|K_M|':len(K),'|K_M intersection D|':len(K & D),'|diagonal subgroup|':len(E)})
print('checked all 10 three-element subsets M')
print('RESULT: '+json.dumps({'passed':True,'D_size':len(D),'cases':cases},sort_keys=True))