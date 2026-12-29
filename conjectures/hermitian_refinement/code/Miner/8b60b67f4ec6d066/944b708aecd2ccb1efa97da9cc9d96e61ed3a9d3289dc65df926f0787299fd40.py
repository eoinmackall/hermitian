import itertools, json, hashlib

def close(gens):
    S = {0}
    for g in gens:
        snapshot = tuple(S)
        S.update(x ^ g for x in snapshot)
    return frozenset(S)

# Independent cross-check: a closed XOR set of size 8 is precisely a 3-dimensional subspace.
Pset = set()
for a,b,c in itertools.combinations(range(1,64),3):
    S = close((a,b,c))
    if len(S) == 8:
        Pset.add(S)
assert len(Pset) == 1395
assert all(len(close(tuple(p))) == 8 for p in Pset)

vs = []
for J in itertools.combinations(range(1,7),4):
    for I in itertools.combinations(range(1,6),4):
        labels = (set(J) & set(range(1,6))) ^ set(I)
        v = sum(1 << (r-1) for r in labels)
        if 6 in J:
            v |= 32
        vs.append(v)
assert len(vs) == 75

selected = []
for P in Pset:
    N = sum(v in P for v in vs)
    if N == 20:
        selected.append(P)
assert len(selected) == 40

def family1(P):
    for i,j,k in itertools.permutations(range(5),3):
        gens = [(1<<i)^(1<<j), (1<<i)^(1<<k), 32|31]
        if close(gens) == P:
            return True
    return False

def family2(P):
    for i,j,k in itertools.permutations(range(5),3):
        gens = [31^(1<<i), 31^(1<<j), 32^(1<<k)]
        if close(gens) == P:
            return True
    return False

assert all(family1(P) or family2(P) for P in selected)
h = hashlib.sha256()
for P in sorted(selected, key=lambda x: sorted(x)):
    for x in sorted(P):
        h.update(x.to_bytes(1,'little'))
result = {'subspaces':len(Pset),'selected':len(selected),'type1':sum(family1(P) for P in selected),'type2':sum(family2(P) for P in selected),'sha256':h.hexdigest()}
print('RESULT: ' + json.dumps(result, sort_keys=True))
