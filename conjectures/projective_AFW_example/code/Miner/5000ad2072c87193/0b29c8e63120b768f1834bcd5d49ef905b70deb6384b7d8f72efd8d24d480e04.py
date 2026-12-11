import json
# Cross-check of the elementary "commutant of M_n = scalars" proof used in the write-up:
#   g E_ij = E_ij g for all i,j  <=>  g = lam*I,  via the entrywise equations
#   g_{ki} delta_{jl} = delta_{ki} g_{jl}.
import sympy as sp
for n in (1,2,3,4,6):
    sy = sp.symbols(f"g00:{n*n}")
    eqs = []
    for i in range(n):
        for j in range(n):
            for k in range(n):
                for l in range(n):
                    eqs.append(sy[k*n+i]*(1 if j==l else 0) - (1 if k==i else 0)*sy[j*n+l])
    sol = sp.linsolve(eqs, list(sy))
    assert len(sol) == 1
    v = list(sol)[0]
    # expect all diagonal entries equal to a free parameter and all off-diagonals 0
    free = list(v)[0]
    for i in range(n):
        for j in range(n):
            e = v[i*n+j]
            if i == j: assert e == free, (n,i,j,e)
            else: assert e == 0, (n,i,j,e)
print("RESULT: " + json.dumps({"commutant_scalars_linear_solve": True,
                               "n_checked": [1,2,3,4,6]}))
