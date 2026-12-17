import json, itertools
Gr = matrix(ZZ, [[4,6,0,0],[6,4,6,4],[0,6,4,0],[0,4,0,0]])
f = vector(ZZ, [4,-2,2,-3])
def vec(t): return vector(ZZ,[int(x) for x in t])
def dot(x,y): return vec(x).dot_product(Gr*vec(y))

assert Gr == Gr.transpose()
assert all(int(Gr[i][i])%2==0 for i in range(4))
E = []
for i in range(4):
    w = vector(ZZ,4); w[i]=1; E.append(w)
for i in range(4):
    for j in range(4):
        assert dot(E[i],E[j]) == ZZ(Gr[i][j]), (i,j)
for c in itertools.product(range(-3,4),repeat=4):
    assert dot(vector(ZZ,list(c)),vector(ZZ,list(c)))%2==0   # even form

h = vector(ZZ, [0,1,0,0]); v = vector(ZZ, [1,0,0,0]); u = vector(ZZ, [1,5,1,0])
vals = {"hh":int(dot(h,h)), "hf":int(dot(h,f)), "vf":int(dot(v,f)),
        "uf":int(dot(u,f)), "uv":int(dot(u,v)), "uh":int(dot(u,h)), "ff":int(dot(f,f)),
        "vh":int(dot(v,h)), "vu":int(dot(v,u)), "fu":int(dot(f,u))}
print(vals)

L = ZZ^4
Lh, Lv, Lu = L(vec(h)), L(vec(v)), L(vec(u))
two = [L(vec([2 if k==i else 0 for k in range(4)])) for i in range(4)]
S = L.submodule(two + [Lh]); Sfull = L.submodule(two + [Lh, L(vec(f))])
print("sanity: h in S:",Lh in S," 2e1 in S:",two[0] in S," e2 in S:",L(vec([0,1,0,0])) in S,
      " f in Sfull:",L(vec(f)) in Sfull, " e1 in Sfull:",L(vec([1,0,0,0])) in Sfull)
print("v in S:", Lv in S, "  v in Sfull:", Lv in Sfull)

# h primitive: elementary divisors of the 1x4 matrix (gcd of entries) and saturation test
ed_h = matrix(ZZ,1,4,[int(t) for t in h]).elementary_divisors()
ed_2h = matrix(ZZ,1,4,[2*int(t) for t in h]).elementary_divisors()
ed_v = matrix(ZZ,1,4,[int(t) for t in v]).elementary_divisors()
print("elementary_divisors h, 2h, v:", ed_h, ed_2h, ed_v)
assert list(ed_h)==[1] and list(ed_2h)==[2]
sat = L.submodule([Lh]).saturation()
print("saturation(Zh) == Zh:", sat == L.submodule([Lh]), " basis:", str(sat.basis()))
assert sat == L.submodule([Lh])

bad = [k for k in range(-9,10) if all((int(v[i]) - k*int(h[i])) % 2 == 0 for i in range(4))]
sols = [(k,m) for k in range(-4,5) for m in itertools.product(range(-4,5),repeat=4)
        if all(int(v[i]) == 2*m[i] + k*int(h[i]) for i in range(4))]
print("k with v-k*h in 2Lambda:", bad, " explicit reps:", sols)
assert bad==[] and sols==[]

assert vals["hh"]==4 and vals["hf"]%16==0 and vals["vf"]%16==4
assert vals["uf"]%16==0 and vals["uv"]%4==2 and vals["uh"]%32==0
assert not (Lv in S)
print("RESULT: " + json.dumps({"h":list(map(int,h)),"v":list(map(int,v)),"u":list(map(int,u)),
    "vals":vals,"v_in_2L_plus_Zh":bool(Lv in S),"v_in_2L_plus_Zh_Zf":bool(Lv in Sfull),
    "ed_h":[int(x) for x in ed_h],"ed_2h":[int(x) for x in ed_2h],"sat_eq":bool(sat==L.submodule([Lh])),
    "k_workable":bad,"explicit_reps":sols}, sort_keys=True))
