import json, itertools

def bit(j,k):
    return 1 << (4*(j-1)+k)

def form(terms):
    v=0
    for j,k in terms:
        v ^= bit(j,k)
    return v

s1=form([(1,k) for k in range(4)])
C=form([(1,1),(3,1),(4,1),(5,1),(6,1),(6,3)])
D=form([(2,1),(3,1),(4,1),(4,3),(5,3),(6,1)])
E=s1 ^ form([(3,1),(4,1),(4,2),(5,0),(6,1),(6,2)])
G=form([(2,1),(2,2),(3,1),(3,2),(5,2),(5,3),(6,1),(6,2)])
J=form([(3,1),(3,2),(5,1),(5,2),(6,1),(6,3)])
U=form([(1,1),(3,1),(3,2),(4,1),(4,2),(4,3),(6,2),(6,3)])
W=form([(2,1),(2,2),(3,1),(3,3),(6,2),(6,3)])

def phi(v):
    out=0
    for j in range(1,7):
        parity=0
        for k in range(4):
            if v & bit(j,k): parity ^= 1
        out |= parity << (j-1)
    p2=p6=0
    for k in (0,2):
        if v & bit(2,k): p2 ^= 1
        if v & bit(6,k): p6 ^= 1
    out |= p2 << 6
    out |= p6 << 7
    return out

names=['C','D','E','G','J','U','W']
vecs={'C':C,'D':D,'E':E,'G':G,'J':J,'U':U,'W':W}
images={n:phi(v) for n,v in vecs.items()}
solutions=[]
for s,t,delta in itertools.product((0,1), repeat=3):
    eq1=images['U'] ^ (images['C'] if s else 0) ^ (images['E'] if t else 0)
    eq2=images['W'] ^ (images['J'] if s else 0) ^ (images['G'] if t else 0) ^ (images['D'] if delta else 0)
    if eq1==0 and eq2==0:
        solutions.append((s,t,delta))
assert solutions==[(1,1,0)], solutions
assert (images['U'] ^ images['C'] ^ images['E'])==0
assert (images['W'] ^ images['J'] ^ images['G'])==0
result={
    'phi_images_hex':{n:hex(images[n]) for n in names},
    'phi_images_bits_msb_first':{n:format(images[n],'08b') for n in names},
    'equation1_at_claim_hex':hex(images['U'] ^ images['C'] ^ images['E']),
    'equation2_at_claim_hex':hex(images['W'] ^ images['J'] ^ images['G']),
    'solutions_st_d':solutions,
}
print(json.dumps(result,sort_keys=True))
print('RESULT: '+json.dumps(result,sort_keys=True))