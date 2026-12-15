import json
from fractions import Fraction

G = [[4,6,0,0],
     [6,4,6,4],
     [0,6,4,0],
     [0,4,0,0]]

# symmetry check
for i in range(4):
    for j in range(4):
        assert G[i][j]==G[j][i]

f = [4,-2,2,-3]
v = [1,0,0,0]

def dot(a,b):
    return sum(a[i]*G[i][j]*b[j] for i in range(4) for j in range(4))

def Gx(x):  # vector representing y -> x·y  (i.e. G x)
    return [sum(G[i][j]*x[j] for j in range(4)) for i in range(4)]

Gf = Gx(f)
claim1 = dot(v,f)
# claim2: x·f = x · (Gf) = sum x_i * Gf_i ; divisible by 4 for all x iff all Gf_i divisible by 4
claim2_coeffs_div4 = all(c % 4 == 0 for c in Gf)

# brute-force check of claim 2 on a box of x
bad = []
R = range(-6,7)
for x0 in R:
    for x1 in R:
        for x2 in R:
            for x3 in R:
                x=[x0,x1,x2,x3]
                if dot(x,f) % 4 != 0:
                    bad.append(x)
assert not bad

# claim 3: search u in a box
sols=[]
for u0 in R:
    for u1 in R:
        for u2 in R:
            for u3 in R:
                u=[u0,u1,u2,u3]
                if dot(u,f)%16==0 and dot(v,u)%4==2:
                    sols.append(u)
sols.sort()
result = dict(Gf=Gf, vdotf=claim1, claim2_coeffs_div4=claim2_coeffs_div4,
              Gf_div4=[c//4 for c in Gf],
              num_solutions_in_box=len(sols), example=sols[0] if sols else None,
              example_check=dict(udotf=dot(sols[0],f), vdotu=dot(v,sols[0])) if sols else None,
              minimal_solutions=sols[:8])
print("RESULT: " + json.dumps(result, sort_keys=True))
