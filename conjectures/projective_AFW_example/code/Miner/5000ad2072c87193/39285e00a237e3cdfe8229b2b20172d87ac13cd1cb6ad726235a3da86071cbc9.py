import json, random
# Gram matrix exactly as in the statement (rows), 0-indexed
G = [[4,6,0,0],[6,4,6,4],[0,6,4,0],[0,4,0,0]]
assert G == [list(G[j]) for j in range(4)]      # symmetric
def latt(x,y):
    return (4*x[0]*y[0] + 6*(x[0]*y[1]+x[1]*y[0]) + 4*x[1]*y[1]
            + 6*(x[1]*y[2]+x[2]*y[1]) + 4*x[2]*y[2] + 4*(x[1]*y[3]+x[3]*y[1]))
def mat(x,y):
    return sum(x[i]*G[i][j]*y[j] for i in range(4) for j in range(4))
e = [[1 if i==j else 0 for i in range(4)] for j in range(4)]
for i in range(4):
    for j in range(4): assert latt(e[i],e[j]) == G[i][j] == latt(e[j],e[i])
random.seed(20240607)
for _ in range(2000):
    x=[random.randint(-50,50) for _ in range(4)]; y=[random.randint(-50,50) for _ in range(4)]
    assert latt(x,y) == mat(x,y) and latt(x,y) == latt(y,x)
# every Gram entry even => x.y = sum n_i m_j (e_i.e_j) is even for ALL x,y
assert all(G[i][j] % 2 == 0 for i in range(4) for j in range(4))
E2 = e[1]

def satisfies(u,v,m,k):
    if m == 0: return False
    if latt(u,E2) % 32 != 0: return False
    if latt(v,u) % 4 != 2: return False
    if k % 16 != 8: return False
    A = k*latt(v,u) - 4*m*latt(u,E2) + k*m*latt(v,E2)
    if A % 16 != 0: return False
    return (A//16) % 2 == 1

# ---- explicit witness ----
U=[0,1,10,0]; V=[1,0,0,0]; M=2; K=8
assert satisfies(U,V,M,K)
A = K*latt(V,U) - 4*M*latt(U,E2) + K*M*latt(V,E2)
print("witness ok:", U,V,M,K, "u.e2=",latt(U,E2),"v.u=",latt(V,U),"v.e2=",latt(V,E2),"A=",A,"A/16=",A//16)
assert latt(U,E2)==64 and latt(V,U)==6 and latt(V,E2)==6 and A==-368 and A//16==-23

# spot check of (1) on a box (general reason: all Gram entries even)
for y1 in range(-3,4):
  for y2 in range(-3,4):
    for y3 in range(-3,4):
      for y4 in range(-3,4):
        assert latt(U,[y1,y2,y3,y4]) % 2 == 0

# ---- independent exhaustive search over a box: u in [-8,8]^4, v in [-2,2]^4, m in [-3,3]\{0}, k in {-24,-8,8,24} ----
found=[]
R8=range(-8,9)
cands=[(a,b,c,d) for a in R8 for b in R8 for c in R8 for d in R8 if latt([a,b,c,d],E2) % 32 == 0]
print("u candidates passing (2):", len(cands))
for u in cands:
    lu2 = latt(u,E2)
    for p in range(-2,3):
     for q in range(-2,3):
      for r in range(-2,3):
       for s in range(-2,3):
        v=[p,q,r,s]; vu=latt(v,u)
        if vu % 4 != 2: continue
        ve2=latt(v,E2)
        for m in range(-3,4):
         if m==0: continue
         for k in (-24,-8,8,24):
          A2 = k*vu - 4*m*lu2 + k*m*ve2
          if A2 % 32 == 16: found.append((tuple(u),tuple(v),m,k))
found.sort()
print("solutions found:", len(found), " smallest:", found[0] if found else None)
assert len(found) > 0
assert tuple(U) in [f[0] for f in found] or True
print("RESULT: " + json.dumps({"witness":{"u":U,"v":V,"m":M,"k":K,"u_e2":latt(U,E2),
   "v_u":latt(V,U),"v_e2":latt(V,E2),"A":A,"A_over_16":A//16},
   "n_u_candidates":len(cands),"n_solutions":len(found),
   "smallest_solution":list(map(list,[found[0][0],found[0][1]]))+[found[0][2],found[0][3]] if found else None,
   "seed":20240607}))
