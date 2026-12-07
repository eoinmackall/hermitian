import json
from sage.all import ZZ, matrix

def p(G, x, y):
    n = len(x)
    return sum(x[i]*y[j]*G[i,j] for i in range(n) for j in range(n))

def qform(G, c):
    return p(G, c, c)

# Lambda3 = Z^3 with Gram [[4,1,0],[1,2,0],[0,0,2]], H = e1:
# even lattice, H.H = 4, but H.Lambda = Z (counterexample to "evenness is exhaustive over {2Z, 4Z}")
G3 = matrix(ZZ, [[4,1,0],[1,2,0],[0,0,2]])
for a in range(-6,7):
    for b in range(-6,7):
        for c in range(-6,7):
            assert qform(G3, [a,b,c]) == 4*a*a + 2*a*b + 2*b*b + 2*c*c   # exact formula
            assert qform(G3, [a,b,c]) % 2 == 0                            # even on the box
assert qform(G3, [1,0,0]) == 4                                            # H.H = 4
assert p(G3, [1,0,0], [0,1,0]) == 1                                       # H.e2 = 1, an odd value
img3 = sorted(set(4*a + b for a in range(-6,7) for b in range(-6,7)))     # H.(a,b,c) = 4a+b
assert img3 == list(range(-30,31))                                        # hits every int in [-30,30]
print("RESULT: " + json.dumps({"L3": "even; H=e1, H.H=4; H.e2=1 (odd); 4a+b on box a,b in [-6,6] equals all ints in [-30,30], so H.Lambda = Z"}))
