import json
from itertools import product
G = [[4,6,0,0],[6,4,6,4],[0,6,4,0],[0,4,0,0]]
f = [4,-2,2,-3]
def dot(a,b):
    return sum(G[i][j]*a[i]*b[j] for i in range(4) for j in range(4))
import sympy as sp
def sat(x):
    M = sp.Matrix([x, f])
    d = M.smith_normal_form() if hasattr(M,'smith_normal_form') else None
    # compute gcd of entries and gcd of 2x2 minors
    g1 = 0
    for e in M: g1 = sp.gcd(g1, e)
    g2 = 0
    for c1 in range(4):
        for c2 in range(c1+1,4):
            m = M[0,c1]*M[1,c2]-M[0,c2]*M[1,c1]
            g2 = sp.gcd(g2,m)
    return (g1, g2)
sols = []
N = 8
for a in product(range(-N,N+1), repeat=4):
    if dot(a,a) == -8 and dot(a,f) == 8:
        g1,g2 = sat(list(a))
        sols.append((list(a), int(g1), int(g2)))
print("num sols in box", len(sols))
sat_sols = [s for s in sols if s[1]==1 and s[2]==1]
print("saturated ones", len(sat_sols))
for s in sat_sols[:15]: print(s)
print("RESULT:", json.dumps({"n":len(sols), "nsat":len(sat_sols), "first": sat_sols[:6]}))
