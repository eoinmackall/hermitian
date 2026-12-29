import json

# Coordinates are (j,k), with j in {1,...,6} and k in {0,1,2,3}.
def form(items):
    return set(items)

C = form([(1,1),(3,1),(4,1),(5,1),(6,1),(6,3)])
D = form([(2,1),(3,1),(4,1),(4,3),(5,3),(6,1)])
E = form([(1,k) for k in range(4)] + [(3,1),(4,1),(4,2),(5,0),(6,1),(6,2)])
G = form([(2,1),(2,2),(3,1),(3,2),(5,2),(5,3),(6,1),(6,2)])
J = form([(3,1),(3,2),(5,1),(5,2),(6,1),(6,3)])
U = form([(1,1),(1,2),(3,1),(5,1),(5,2),(5,3),(6,2),(6,3)])
W = form([(1,1),(3,1),(3,2),(4,1),(4,2),(4,3),(6,2),(6,3)])

def phi(f):
    out = [sum((j,k) in f for k in range(4)) % 2 for j in range(1,7)]
    out.append(sum((2,k) in f for k in (0,2)) % 2)
    out.append(sum((6,k) in f for k in (0,2)) % 2)
    return tuple(out)

def add(*vecs):
    return tuple(sum(vals) % 2 for vals in zip(*vecs))

def scale(a,v):
    return tuple(a*x for x in v)

names = ['C','D','E','G','J','U','W']
forms = [C,D,E,G,J,U,W]
vecs = {name: phi(f) for name,f in zip(names,forms)}
solutions = []
for s in (0,1):
    for t in (0,1):
        eq1 = add(vecs['U'],scale(s,vecs['C']),scale(t,vecs['E']))
        if eq1 == (0,)*8:
            for delta in (0,1):
                eq2 = add(vecs['W'],scale(s,vecs['J']),scale(t,vecs['G']),scale(delta,vecs['D']))
                if eq2 == (0,)*8:
                    solutions.append((s,t,delta))
        # Record all equation-1 failures/successes for transparency.
        print('s,t=',s,t,'eq1=',eq1,'eq1_zero=',eq1==(0,)*8)
print('vectors=',json.dumps({k:list(v) for k,v in vecs.items()},sort_keys=True))
print('second-equation values for surviving s,t:')
for s in (0,1):
    for t in (0,1):
        if add(vecs['U'],scale(s,vecs['C']),scale(t,vecs['E'])) == (0,)*8:
            for delta in (0,1):
                print((s,t,delta), add(vecs['W'],scale(s,vecs['J']),scale(t,vecs['G']),scale(delta,vecs['D'])))
assert solutions == [], solutions
print('RESULT: ' + json.dumps({'solutions':solutions,'vectors':{k:list(v) for k,v in sorted(vecs.items())}},sort_keys=True))