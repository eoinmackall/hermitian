import json
I=[(x,y) for x in range(4) for y in range(2)]
def add(u,v): return ((u[0]+v[0])%4,(u[1]+v[1])%2)
def sub(u,v): return ((u[0]-v[0])%4,(u[1]-v[1])%2)
def neg(u): return ((-u[0])%4,(-u[1])%2)
twoI={(0,0),(2,0)}
targets=[{(0,0),(0,1)}, {(0,0),(2,1)}, {(0,0),(1,0),(2,0),(3,0)}, {(0,0),(1,1),(2,0),(3,1)}, {(0,0),(2,0),(0,1),(2,1)}]
def generated(a,b):
    G={(0,0)}
    changed=True
    while changed:
        changed=False
        for u in list(G):
            for v in (a,b):
                w=add(u,v)
                if w not in G:
                    G.add(w); changed=True
    return G
solutions=[]
bad=[]
for a in I:
    for b in I:
        vals=[a,b,sub(a,b)]
        if sum(v in twoI for v in vals)==1:
            G=generated(a,b)
            solutions.append((a,b,G))
            if G not in targets:
                bad.append((a,b,sorted(G)))
assert len(solutions) == 36
assert not bad
assert {tuple(sorted(g)) for _, _, g in solutions} == {tuple(sorted(g)) for g in targets}
print('hypothesis pairs',len(solutions))
print('bad',bad)
print('distinct generated subgroups', sorted({tuple(sorted(g)) for _,_,g in solutions}))
print('solutions', [(a,b,sorted(g)) for a,b,g in solutions])
print('RESULT: '+json.dumps({'hypothesis_count':len(solutions),'bad_count':len(bad),'bad':bad},sort_keys=True))