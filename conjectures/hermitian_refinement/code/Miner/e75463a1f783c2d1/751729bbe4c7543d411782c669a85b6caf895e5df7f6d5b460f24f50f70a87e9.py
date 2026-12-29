import itertools, json
# Each u_i is a sparse integral linear combination of components C_{j,k}.
# Indices k are taken modulo 4.
def add(d, comp, coefficient=1):
    j,k=comp
    d[(j,k%4)] = d.get((j,k%4),0)+coefficient
    if d[(j,k%4)] == 0:
        del d[(j,k%4)]
def combo(terms):
    d={}
    for comp,coefficient in terms:
        add(d,comp,coefficient)
    return d
def sub(a,b):
    d=dict(a)
    for comp,c in b.items():
        add(d,comp,-c)
    return d
def pair(a,b):
    # Intersection form of an I_4 cycle: diagonal -2, adjacent 1,
    # all other pairs (including different fibers) 0.
    total=0
    for (j,k),ca in a.items():
        for (l,m),cb in b.items():
            if j != l:
                continue
            delta=(m-k)%4
            if delta==0:
                total += ca*cb*(-2)
            elif delta in (1,3):
                total += ca*cb
    return total
u1=combo([((1,1),1),((3,1),1),((4,1),1),((5,1),1),((6,1),1),((6,2),2),((6,3),1)])
u2=combo([((3,1),1),((3,2),1),((5,1),1),((5,2),1),((6,1),1),((6,2),2),((6,3),1)])
u3=combo([((3,1),1),((4,1),1),((4,2),1),((5,1),1),((5,2),1),((5,3),1),((6,1),1),((6,2),1)])
u4=combo([((2,1),1),((2,2),1),((3,1),1),((3,2),1),((5,2),1),((5,3),1),((6,1),1),((6,2),1)])
us=[u1,u2,u3,u4]
witnesses=[((3,1),-1),((4,1),-1),((2,0),-1),((3,1),1),((2,0),-1),((2,0),-1)]
values={}
for (i,j),(witness,expected) in zip(itertools.combinations(range(4),2),witnesses):
    d=sub(us[i],us[j])
    value=pair(d,combo([(witness,1)]))
    assert value==expected, ((i,j),value,expected)
    assert value%4 != 0
    values[f"{i+1}{j+1}"]={"component":witness,"intersection":value}
# Also check the six simplified difference formulas used in the proof.
def terms(comp):
    return [(c,v) for c,v in comp.items()]
expected_differences={
 (0,1):combo([((1,1),1),((4,1),1),((3,2),-1),((5,2),-1)]),
 (0,2):combo([((1,1),1),((4,2),-1),((5,2),-1),((5,3),-1),((6,2),1),((6,3),1)]),
 (0,3):combo([((1,1),1),((2,1),-1),((2,2),-1),((3,2),-1),((4,1),1),((5,1),1),((5,2),-1),((5,3),-1),((6,2),1),((6,3),1)]),
 (1,2):combo([((3,2),1),((4,1),-1),((4,2),-1),((5,3),-1),((6,2),1),((6,3),1)]),
 (1,3):combo([((2,1),-1),((2,2),-1),((5,1),1),((5,3),-1),((6,2),1),((6,3),1)]),
 (2,3):combo([((2,1),-1),((2,2),-1),((3,2),-1),((4,1),1),((4,2),1),((5,1),1)]),
}
for pair_index,expected in expected_differences.items():
    assert sub(us[pair_index[0]],us[pair_index[1]])==expected
print(json.dumps(values,sort_keys=True))
print("RESULT: "+json.dumps({"all_six_distinctness_obstructions_verified":True,"values":values},sort_keys=True))