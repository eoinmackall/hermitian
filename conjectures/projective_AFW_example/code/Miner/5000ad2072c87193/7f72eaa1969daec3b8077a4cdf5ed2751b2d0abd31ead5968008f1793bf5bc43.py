import json

# ---- Part A: the bidegree rule for differentials, first quadrant, q<=2 ----
# d_r : E_r^{p,q} -> E_r^{p+r, q-r+1}; valid iff p>=0, q>=0, q<=QMAX, target p'>=0, 0<=q'<=QMAX.
QMAX = 2
def diff_exists(p,q,r):
    P,Q = p+r, q-r+1
    return (p>=0 and q>=0 and q<=QMAX and P>=0 and Q>=0 and Q<=QMAX)

# terms whose fate we must control: total degree <=2, plus the target (3,0) of d_2^{1,1}
TERMS = [(0,0),(1,0),(0,1),(2,0),(1,1),(0,2),(3,0)]
out = {}
for (p,q) in TERMS:
    lst = []
    for r in range(2, 12):
        # outgoing from (p,q)
        if diff_exists(p,q,r): lst.append(('out', r, (p+r, q-r+1)))
        # incoming to (p,q): source (p-r, q+r-1)
        sp, sq = p-r, q+r-1
        if diff_exists(sp,sq,r) and (sp,sq) != (p,q): lst.append(('in', r, (sp,sq)))
    out[f"{p},{q}"] = lst

expected = {
 "0,0": [],
 "1,0": [],
 "0,1": [("out",2,(2,0))],
 "2,0": [("in",2,(0,1))],
 "1,1": [("out",2,(3,0))],
 "0,2": [("out",2,(2,1)), ("out",3,(3,0))],
 "3,0": [("in",2,(1,1)), ("in",3,(0,2))],
}
assert out == expected, (out, expected)

# no d_3^{0,1} and no d_3^{1,1} anywhere:
assert not diff_exists(0,1,3), "d_3^{0,1} exists!"
assert not diff_exists(1,1,3), "d_3^{1,1} exists!"
# and no differential of any order r>=3 hits or leaves (0,1),(1,1),(1,0),(2,0)
for (p,q) in [(0,1),(1,1),(1,0),(2,0)]:
    for r in range(3,12):
        assert not diff_exists(p,q,r), (p,q,r)

# the complete list of differentials (any r>=2, p<=6, q<=2) touching TERMS
touching = set()
for p in range(0,7):
    for q in range(0,QMAX+1):
        for r in range(2,12):
            if diff_exists(p,q,r):
                if (p,q) in TERMS or (p+r,q-r+1) in TERMS:
                    touching.add((r,(p,q),(p+r,q-r+1)))
touching = sorted([(r, f"{a},{b}", f"{c},{d}") for (r,(a,b),(c,d)) in touching])
assert set(x[0:1] for x in touching) <= {(2,),(3,)}
assert sorted(set((r,s) for r,s,t in touching)) == [(2,"0,1"),(2,"0,2"),(2,"1,1"),(3,"0,2")], touching

# ---- Part B: E_2 dimensions for E -> E' = E/G, G = (Z/4)^2 ----
dH = lambda p: p+1              # dim H^p((Z/4)^2, F_2), Milnor + Kunneth
m  = {0:1, 1:2, 2:1}            # Betti numbers of a real 2-torus (E and E')
def e2(p,q):
    if q<0 or q>QMAX or p<0: return 0
    return dH(p)*m[q]
abut = {0:1, 1:2, 2:1}           # H^n(E', F_2)

# ---- Part C: exhaustive rank enumeration over EXACTLY the four differentials ----
survivors=[]; considered=0
E10 = e2(1,0)                    # untouched
for ra in range(0, min(e2(0,1), e2(2,0))+1):            # rk d_2^{0,1}
    E01 = e2(0,1) - ra                                   # = ker d_2^{0,1} (nothing else touches (0,1))
    if E10 + E01 != abut[1]: continue                    # total degree 1
    for rb in range(0, min(e2(1,1), e2(3,0))+1):         # rk d_2^{1,1}
        E11 = e2(1,1) - rb                               # = ker d_2^{1,1}
        E20 = e2(2,0) - ra                               # only incoming d_2^{0,1}
        E30_after_b = e2(3,0) - rb
        for rc in range(0, min(e2(0,2), e2(2,1))+1):     # rk d_2^{0,2}
            ker_c = e2(0,2) - rc                         # E_3^{0,2}
            for rd in range(0, min(ker_c, E30_after_b)+1):   # rk d_3^{0,2}
                considered += 1
                E02 = ker_c - rd
                E30 = E30_after_b - rd
                if E20 + E11 + E02 != abut[2]: continue
                if E10+E01 != abut[1]: continue
                if E30 < 0: continue
                survivors.append(dict(ra=ra, rb=rb, rc=rc, rd3=rd,
                    E_inf={'0,0':e2(0,0),'1,0':E10,'0,1':E01,'2,0':E20,
                           '1,1':E11,'0,2':E02,'3,0':E30}))
assert considered>0 and survivors, (considered,)
# every survivor: (1,1) killed
assert all(s['E_inf']['1,1']==0 for s in survivors)
assert all(s['ra']==2 and s['rb']==4 for s in survivors), survivors
assert all(s['E_inf']['2,0']==1 and s['E_inf']['0,1']==0 for s in survivors)
# also consistent with total degree 3 abutment dim H^3(E',F_2)=0
assert all(s['E_inf']['3,0']==0 for s in survivors)

survivors = sorted(survivors, key=lambda s:(s['ra'],s['rb'],s['rc'],s['rd3']))
res = dict(differentials_touching_terms=touching,
           no_d3_01_and_no_d3_11=True,
           e2dims={f"{p},{q}": e2(p,q) for p in range(4) for q in range(3)},
           configurations_considered=considered,
           num_survivors=len(survivors),
           survivors=survivors,
           E_inf_11_zero_in_all=True,
           forced=dict(rk_d2_01=2, rk_d2_11=4, E_inf_11=0),
           note="considered counts rank quadruples passing the total-degree-1 equality")
print("RESULT: " + json.dumps(res, sort_keys=True))
