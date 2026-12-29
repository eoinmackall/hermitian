import json,itertools
# generator images under Phi, coordinates mod 2
# first six coordinates are row sums over k in Z/4; last two are even-k sums for rows 2 and 6.
def phi(terms):
    # terms are (j,k), k represented 0,1,2,3
    v=[0]*8
    for j,k in terms:
        v[j-1]^=1
        if k%2==0:
            if j==2: v[6]^=1
            if j==6: v[7]^=1
    return tuple(v)
C=[(1,1),(3,1),(4,1),(5,1),(6,1),(6,3)]
D=[(2,1),(3,1),(4,1),(4,3),(5,3),(6,1)]
E=[(1,0),(1,1),(1,2),(1,3),(3,1),(4,1),(4,2),(5,0),(6,1),(6,2)]
G=[(2,1),(2,2),(3,1),(3,2),(5,2),(5,3),(6,1),(6,2)]
J=[(3,1),(3,2),(5,1),(5,2),(6,1),(6,3)]
U1=[(1,1),(3,1),(3,2),(3,3),(4,1),(5,1),(5,2),(5,3)]
U3=[(2,1),(2,2),(3,1),(3,2),(3,3),(4,1),(4,2),(5,3)]
names=['C','D','E','G','J','U1','U3']
exprs=[C,D,E,G,J,U1,U3]
vecs={n:phi(a) for n,a in zip(names,exprs)}
print(vecs)
sol=[]
for s,t,delta in itertools.product(range(2),repeat=3):
    a=tuple(vecs['U1'][i]^((s*vecs['C'][i])%2)^((t*vecs['E'][i])%2) for i in range(8))
    b=tuple(vecs['U3'][i]^((s*vecs['J'][i])%2)^((t*vecs['G'][i])%2)^((delta*vecs['D'][i])%2) for i in range(8))
    if a==(0,)*8 and b==(0,)*8: sol.append((s,t,delta))
    print((s,t,delta),a,b,a==(0,)*8,b==(0,)*8)
print('solutions',sol)
assert not sol
print('RESULT: '+json.dumps({'vectors':vecs,'solutions':sol},sort_keys=True))