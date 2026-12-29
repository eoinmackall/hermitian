import itertools, json

# Vectors are 6-bit integers; bit k corresponds to e_{k+1}.
def add(a,b): return a^b

def span3(a,b,c):
    out=set()
    for x in range(8):
        v=0
        if x&1: v ^= a
        if x&2: v ^= b
        if x&4: v ^= c
        out.add(v)
    return frozenset(out)

# Every 3-dimensional subspace is the span of some triple of its nonzero vectors.
nonzero=range(1,64)
subspaces=set()
for a,b,c in itertools.combinations(nonzero,3):
    s=span3(a,b,c)
    if len(s)==8:
        subspaces.add(s)
subspaces=sorted(subspaces, key=lambda s: tuple(sorted(s)))
assert len(subspaces)==1395, len(subspaces)
assert all(len(s)==8 for s in subspaces)
subspace_index={s:i for i,s in enumerate(subspaces)}

five=set(range(1,6))
six=set(range(1,7))
Js=[set(J) for J in itertools.combinations(range(1,7),4)]
Is=[set(I) for I in itertools.combinations(range(1,6),4)]
assert len(Js)==15 and len(Is)==5

def vector(J,I):
    support=(J & five) ^ I  # symmetric difference
    if 6 in J: support.add(6)
    v=0
    for j in support: v |= 1 << (j-1)
    return v

pairs=[(J,I,vector(J,I)) for J in Js for I in Is]
assert len({(tuple(sorted(J)),tuple(sorted(I))) for J,I,v in pairs})==75

def N(P):
    return sum(v in P for J,I,v in pairs)

counts={s:N(s) for s in subspaces}
selected=[s for s in subspaces if counts[s]==18]
assert len(selected)==10, len(selected)

# S_5 action on coordinate bitmasks.
def action(v,perm):
    # perm[i] = image of e_{i+1}, for i=0..4; e_6 fixed.
    w=0
    for i in range(6):
        if v>>i & 1:
            j=perm[i] if i<5 else 5
            w |= 1 << j
    return w

def acted_subspace(P,perm):
    return frozenset(action(v,perm) for v in P)

perms=list(itertools.permutations(range(5)))
assert len(perms)==120
# Verify group action on all subspaces and count all orbits among selected.
for P in subspaces:
    for p in perms:
        assert acted_subspace(P,p) in subspace_index
selected_set=set(selected)
seen=set()
orbits=[]
for P in selected:
    if P in seen: continue
    orb={acted_subspace(P,p) for p in perms}
    assert orb <= selected_set
    seen |= orb
    orbits.append(sorted(orb,key=lambda s:tuple(sorted(s))))
assert len(orbits)==1 and len(orbits[0])==10 and seen==selected_set

# Representative from the statement.
e=[1<<i for i in range(6)]
R=span3(e[0]^e[1], e[0]^e[2]^e[3]^e[4], e[5]^e[0])
assert len(R)==8 and counts[R]==18 and R in selected_set

# Canonical serialization of each selected subspace as sorted members.
selected_data=[sorted(tuple(sorted(s)) for s in orb) for orb in orbits]
# Actually one orbit; print its ten members in canonical order.
result={
    'number_of_3d_subspaces':len(subspaces),
    'number_N18':len(selected),
    'number_selected_orbits':len(orbits),
    'orbit_size':len(orbits[0]),
    'representative_members':sorted(R),
    'representative_N':counts[R],
    'selected_members_by_subspace':[sorted(s) for s in selected_data[0]],
    'N_distribution':{str(k):sum(1 for s in subspaces if counts[s]==k) for k in sorted(set(counts.values()))}
}
print('RESULT: '+json.dumps(result,sort_keys=True))