import json
G = Matrix(ZZ, [[4,6,0,0],[6,4,6,4],[0,6,4,0],[0,4,0,0]])
f = vector(ZZ, [4,-2,2,-3])
h = vector(ZZ, [-6,3,-4,5])
u = vector(ZZ, [-5,-1,-5,-4])
v = vector(ZZ, [-6,-6,-5,-5])

def dot(p,q): return int(p*G*q)

res = {}
res['Gf'] = [int(t) for t in (G*f)]
res['Gh'] = [int(t) for t in (G*h)]
res['Gu'] = [int(t) for t in (G*u)]
res['hh'] = dot(h,h)
res['hf']  = dot(h,f)
res['uh']  = dot(u,h)
res['uf']  = dot(u,f)
res['vf']  = dot(v,f)
res['vu']  = dot(v,u)
res['vh']  = dot(v,h)
res['ff']  = dot(f,f)
res['gcd_h'] = int(gcd([int(t) for t in h]))
res['all_gram_entries_even'] = bool(all(G[i,j] % 2 == 0 for i in range(4) for j in range(4)))
# symmetric?
res['symmetric'] = bool(G == G.transpose())

# ---- the eight clauses, checked as assertions ----
assert res['hh'] == 4
assert res['gcd_h'] == 1
assert res['hf'] % 16 == 0
assert res['uh'] == 0
assert res['uf'] % 16 == 0
assert res['vf'] % 16 == 4
assert res['vu'] % 4 == 2
assert res['vh'] % 4 == 2

# last clause: x.u even for EVERY x in Lambda.  Since the pairing is Z-bilinear and
# every Gram entry is even, x.u = sum_i u_i (G x)_i and (Gx)_i is even for all x;
# verify on all 2^4 residue classes of Lambda/2Lambda (enough: parity of x.u depends
# only on x mod 2 because all Gram entries are even).
bad = []
for a in range(2):
  for b in range(2):
    for c in range(2):
      for d in range(2):
        x = vector(ZZ,[a,b,c,d])
        if dot(x,u) % 2 != 0: bad.append([a,b,c,d])
assert bad == []
res['u_pairing_odd_classes_found'] = len(bad)

# also verify parity of x.u over a bigger box, and that Gram matrix really is as claimed
assert [[int(G[i,j]) for j in range(4)] for i in range(4)] == [[4,6,0,0],[6,4,6,4],[0,6,4,0],[0,4,0,0]]
odd = 0
for a in range(-5,6):
  for b in range(-5,6):
    x = vector(ZZ,[a,b,1,-2])
    for c in range(-5,6):
      for d in range(-5,6):
        y = vector(ZZ,[c,d,-3,4])
        if dot(x,y) % 2 != 0: odd += 1
res['odd_pairings_in_box'] = odd
print("RESULT: " + json.dumps(res, sort_keys=True, default=int))
