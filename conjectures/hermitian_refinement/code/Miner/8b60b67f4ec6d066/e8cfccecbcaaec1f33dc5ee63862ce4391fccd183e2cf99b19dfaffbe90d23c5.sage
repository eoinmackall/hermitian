import json

# Build the K3 lattice Lambda = U^{oplus 3} perp E8(-1)^{oplus 2} in its standard basis.
# Basis order: e1,f1,e2,f2,e3,f3  (three hyperbolic planes), then 8 roots of E8(-1), then 8 more.
def Ublock():
    return matrix(ZZ, [[0,1],[1,0]])

# E8 Cartan matrix in Bourbaki simple-root order: chain 1-2-3-4-5-6-7 with branch 3-8
A8 = matrix(ZZ, 8, 8)
for i in range(8):
    A8[i,i] = 2
for i in range(7):
    A8[i,i+1] = A8[i+1,i] = -1
# note: A8 as built is the Cartan matrix of type A8 (affine chain of 8 nodes)? No!
# E8's Dynkin diagram is NOT a chain of 8 nodes. Use the standard E8 Cartan matrix:
E8 = matrix(ZZ, [
 [ 2,-1, 0, 0, 0, 0, 0, 0],
 [-1, 2,-1, 0, 0, 0, 0, 0],
 [ 0,-1, 2,-1, 0, 0, 0,-1],
 [ 0, 0,-1, 2,-1, 0, 0, 0],
 [ 0, 0, 0,-1, 2,-1, 0, 0],
 [ 0, 0, 0, 0,-1, 2,-1, 0],
 [ 0, 0, 0, 0, 0,-1, 2, 0],
 [ 0, 0,-1, 0, 0, 0, 0, 2]])

n = 6 + 16
G = matrix(ZZ, n, n)
for k in range(3):
    G[2*k:2*k+2, 2*k:2*k+2] = Ublock()
for k in range(2):
    G[6+8*k:6+8*k+8, 6+8*k:6+8*k+8] = -E8

# sanity checks on the lattice
assert G == G.transpose()
assert abs(G.det()) == 1, G.det()    # unimodular (|det|=1)
# signature: exact count of positive/negative real roots of the char. poly (all roots real here)
p = PolynomialRing(QQ,'x')
rts = p(G.charpoly().list()).change_ring(AA).roots()
npos = sum(m for r,m in rts if r > 0)
nneg = sum(m for r,m in rts if r < 0)
assert sum(m for r,m in rts) == n, (len(rts), sum(m for r,m in rts))  # all eigenvalues real
assert (npos, nneg) == (3,19), (npos,nneg)
# evenness check: diagonal of G is 0 (U blocks) and -2 (E8(-1) blocks)
assert all(g in (0,-2) for g in [G[i,i] for i in range(n)])

# candidate vectors, integer coordinates in the standard basis
h = vector(ZZ, n); h[0] = 1; h[1] = 1            # e1 + f1
a = vector(ZZ, n); a[0] = 1; a[2] = 2; a[3] = 1  # e1 + 2 e2 + f2

hh = int(h*G*h); aa = int(a*G*a); ha = int(h*G*a)
assert hh == 2 and aa == 4 and ha == 1, (hh,aa,ha)

# membership test a in Z h + 2 Lambda  (h, a are vectors in Z^n; 2Lambda = (2Z)^n in this basis since G unimodular)
# a = m*h + 2*lambda with lambda in Z^n  <=>  (a - m*h) has all even entries; m mod 2 decides, so check m=0,1
inZ_h_2L = any(all(((a - m*h)[i]) % 2 == 0 for i in range(n)) for m in (0,1))
assert not inZ_h_2L

# mod 2 reductions
ah = vector(GF(2), [ZZ(x) for x in a]);  hh2 = vector(GF(2), [ZZ(x) for x in h])
aH = vector(GF(2), [ZZ(x) for x in (a+h)])
image_Zh = set([tuple(vector(GF(2),n)), tuple(hh2)])
checks = {
 "h_dot_h": hh, "a_dot_a": aa, "h_dot_a": ha,
 "a_mod2_nonzero": bool(ah != 0),
 "a_mod2_neq_h_mod2": bool(ah != hh2),
 "a_plus_h_mod2_nonzero": bool(aH != 0),
 "a_plus_h_mod2_neq_h_mod2": bool(aH != hh2),
 "a_notin_Zh_plus_2Lambda": not inZ_h_2L,
 "rank": int(n), "det": int(G.det()), "signature": [int(npos), int(nneg)], "unimodular": True,
}
# also brute-force double check the membership: solve over Z for m in range(-6,7)
brute = any( ((a - m*h) / 2).list() == ((a - m*h)/2).list() and all(((a - m*h)[i]) % 2 == 0 for i in range(n)) for m in range(-6,7))
checks["brute_m_range_no_solution"] = not brute
# the E8 Cartan matrix itself: symmetric, diag 2, det 1, positive definite (=> even unimodular rank 8 => E8)
assert E8 == E8.transpose() and all(E8[i,i]==2 for i in range(8))
assert int(E8.det()) == 1
rp = p(E8.list() and E8.charpoly().list()).change_ring(AA).roots()
assert sum(m for r,m in rp) == 8 and all(r>0 for r,m in rp)
checks["E8_is_E8"] = True
print("h coords (nonzero):", [(i,int(v)) for i,v in enumerate(h) if v])
print("a coords (nonzero):", [(i,int(v)) for i,v in enumerate(a) if v])
print("RESULT: " + json.dumps(checks, sort_keys=True))
