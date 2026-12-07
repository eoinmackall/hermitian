import json
from sage.all import ZZ, matrix

def qform(G, c):
    n = len(c)
    return sum(c[i]*c[j]*G[i,j] for i in range(n) for j in range(n))

# ---------- L1 (2Z-case): basis (h,n), Gram [[4,2],[2,2]], H=h=(1,0) ----------
G1 = matrix(ZZ, [[4,2],[2,2]])
for a in range(-8,9):
    for b in range(-8,9):
        assert qform(G1,[a,b]) % 2 == 0, (a,b)          # even
assert qform(G1,[1,0]) == 4                             # H.H = 4
img1 = set(4*a + 2*b for a in range(-10,11) for b in range(-10,11))  # H.(a h+b n)=4a+2b
assert img1 <= {2*k for k in range(-40,40)}
assert img1 == {2*k for k in range(-30,31)}            # H.Lambda = 2Z (within range)
assert (4*0 + 2*1) == 2                                # w=n -> H.w = 2 == 2 mod 4
c1 = "L1: even, H.H=4, H.Lambda=2Z, exists w(n) with H.w=2 (==2 mod 4)"

# ---------- L2 (4Z-case): basis (h,g), Gram [[4,0],[0,8]], H=h=(1,0) ----------
G2 = matrix(ZZ, [[4,0],[0,8]])
for a in range(-8,9):
    for b in range(-8,9):
        assert qform(G2,[a,b]) % 2 == 0, (a,b)          # even
assert qform(G2,[1,0]) == 4                             # H.H = 4
img2 = set(4*a + 0*b for a in range(-8,9) for b in range(-8,9))  # H.(a h+b g)=4a
assert img2 == {4*k for k in range(-8,9)}              # H.Lambda = 4Z
assert all(v % 4 == 0 for v in img2)                   # every H.w in 4Z
c2 = "L2: even, H.H=4, H.Lambda=4Z, every H.w in 4Z (==0 mod 4)"

print(c1); print(c2)
print("RESULT: " + json.dumps({"L1": c1, "L2": c2}))
