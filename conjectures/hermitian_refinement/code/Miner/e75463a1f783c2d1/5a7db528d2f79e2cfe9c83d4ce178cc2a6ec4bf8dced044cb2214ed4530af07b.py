import itertools, json
def subset(t): return frozenset(t)
def add(x,y): return x.symmetric_difference(y)
def perm(sigma,x): return frozenset(sigma[i] for i in x)
Q={subset(()),subset((1,2,3)),subset((1,4,5)),subset((2,3,4,5))}
labels={'0':subset(()),'A':subset((1,)),'B':subset((2,4)),"B'":subset((3,4)),'C':subset((2,)),'C2':subset((3,)),'C3':subset((4,)),'C4':subset((5,))}
label_of_coset={frozenset(add(r,q) for q in Q):name for name,r in labels.items()}
assert len(label_of_coset)==8
gens={'r=(23)':{1:1,2:3,3:2,4:4,5:5},'s=(45)':{1:1,2:2,3:3,4:5,5:4},'t=(24)(35)':{1:1,2:4,3:5,4:2,5:3}}
table={}
for c,name in label_of_coset.items():
    r=labels[name]
    table[name]={gn:label_of_coset[frozenset(add(perm(sig,r),q) for q in Q)] for gn,sig in gens.items()}
print('cosets:')
for name,r in labels.items():
    c=frozenset(add(r,q) for q in Q)
    print(name, ''.join(str(i) for i in sorted(r)) if r else '0', sorted(''.join(map(str,sorted(x))) if x else '0' for x in c))
print('generator action',json.dumps(table,sort_keys=True))
def compose(p,q): return {i:p[q[i]] for i in range(1,6)}
idp={i:i for i in range(1,6)}
H={tuple(sorted(idp.items()))}
changed=True
while changed:
    changed=False
    for h in list(H):
        hp=dict(h)
        for g in gens.values():
            hg=compose(hp,g)
            key=tuple(sorted(hg.items()))
            if key not in H: H.add(key);changed=True
print('generated H size',len(H))
allperms=[]
for p in itertools.permutations(range(1,6)):
    sig={i+1:p[i] for i in range(5)}
    if frozenset(perm(sig,q) for q in Q)==Q:
        allperms.append(tuple(sorted(sig.items())))
assert set(allperms)==set(H)
zero_coset=frozenset(add(subset(()),q) for q in Q)
remaining=set(label_of_coset)-{zero_coset}
orbits=[]
while remaining:
    c=next(iter(remaining))
    orb=set()
    for h in H:
        sig=dict(h)
        orb.add(frozenset(perm(sig,x) for x in c))
    orbits.append(sorted(label_of_coset[x] for x in orb))
    remaining-=orb
orbits.sort()
print('orbits',orbits)
assert orbits==[["A"],["B","B'"],["C","C2","C3","C4"]]
result={'table':table,'orbits':orbits}
print('RESULT: '+json.dumps(result,sort_keys=True))