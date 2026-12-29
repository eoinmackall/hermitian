import itertools, json

# A linear form is represented by its coefficient set in the 24 coordinates (j,k).
def form(*terms):
    return {term for term in terms}

C = form(*[(1,1),(3,1),(4,1),(5,1),(6,1),(6,3)])
D = form(*[(2,1),(3,1),(4,1),(4,3),(5,3),(6,1)])
E = form(*[(1,k) for k in range(4)] + [(3,1),(4,1),(4,2),(5,0),(6,1),(6,2)])
G = form(*[(2,1),(2,2),(3,1),(3,2),(5,2),(5,3),(6,1),(6,2)])
U = form(*[(1,1),(2,1),(2,3),(3,3),(4,1),(5,3)])
W = form(*[(2,1),(2,2),(3,1),(3,2),(3,3),(4,1),(4,2),(5,3)])

def phi(L):
    ans = [sum((j,k) in L for k in range(4)) % 2 for j in range(1,7)]
    ans.append(sum((2,k) in L for k in (0,2)) % 2)
    ans.append(sum((6,k) in L for k in (0,2)) % 2)
    return tuple(ans)

names = ['C','D','E','G','U','W']
imgs = dict(zip(names, map(phi, [C,D,E,G,U,W])))
expected = {
    'C': (1,0,1,1,1,0,0,0),
    'D': (0,1,1,0,1,1,0,0),
    'E': (0,0,1,0,1,0,0,1),
    'G': (0,0,0,0,0,0,1,1),
    'U': (1,0,1,1,1,0,0,0),
    'W': (0,0,1,0,1,0,1,0),
}
assert imgs == expected

def add(*vs):
    return tuple(sum(bits) % 2 for bits in zip(*vs))

solutions = []
for s,t,delta in itertools.product((0,1), repeat=3):
    first = add(imgs['U'], tuple(s*x for x in imgs['C']), tuple(t*x for x in imgs['E']))
    second = add(imgs['W'], tuple(t*x for x in imgs['G']), tuple(delta*x for x in imgs['D']))
    if first == (0,)*8 and second == (0,)*8:
        solutions.append((s,t,delta))
assert solutions == []

# The forced values alone also give a direct contradiction check.
s,t = 1,0
assert add(imgs['U'], imgs['C']) == (0,)*8
assert add(imgs['W'], imgs['D']) == (0,1,0,0,0,1,1,0)
print('RESULT: ' + json.dumps({'images': imgs, 'solutions': solutions}, sort_keys=True, default=str))