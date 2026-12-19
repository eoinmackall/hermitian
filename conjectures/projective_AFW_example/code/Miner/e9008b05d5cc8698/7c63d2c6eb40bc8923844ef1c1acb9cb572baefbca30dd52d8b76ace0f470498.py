import json

G = [(a,b) for a in range(4) for b in range(4)]
add = lambda g,h: ((g[0]+h[0])%4, (g[1]+h[1])%4)
zero = (0,0)
q = (2,0)
p = (1,1)

def generated(gens):
    H = {zero}
    changed = True
    while changed:
        changed = False
        for g in list(H):
            for a in gens:
                z = add(g,a)
                if z not in H:
                    H.add(z)
                    changed = True
    return H

H1 = generated([q,(0,1)])
H2 = generated([(1,0),(0,2)])
H3 = generated([q,p])
assert len(H1) == len(H2) == len(H3) == 8
assert H3 == {(a,b) for a in range(4) for b in range(4) if (a-b)%2 == 0}

def c2(h,k):
    # i^(2*h[0]*k[1]) = (-1)^(h[0]*k[1])
    return -1 if (h[0]*k[1]) % 2 else 1

u1 = {h: 1 for h in H1}
u2 = {h: 1 for h in H2}
u3 = {h: (1 if h[1] in (0,1) else -1) for h in H3}
assert u3[zero] == 1
for H,u in ((H1,u1),(H2,u2),(H3,u3)):
    for h in H:
        for k in H:
            assert c2(h,k) == u[h]*u[k]//u[add(h,k)]

# Check the closed-form definition u_3(a,b)=(-1)^(b(b-1)/2).
for h in H3:
    b = h[1]
    assert u3[h] == (-1)**(b*(b-1)//2)

print(json.dumps({"H3": sorted(H3), "u3": {str(h):u3[h] for h in sorted(H3)}, "checks": "all 3*64 cocycle identities passed"}, sort_keys=True))
print("RESULT: " + json.dumps({"ok": True, "orders": [len(H1),len(H2),len(H3)]}, sort_keys=True))