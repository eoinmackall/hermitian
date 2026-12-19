import json
from itertools import product

# Exact enumeration of all 2x2 matrices over F2.
def add(A,B):
    return tuple((A[i]+B[i])%2 for i in range(4))
def mul(A,B):
    return ((A[0]*B[0]+A[1]*B[2])%2,
            (A[0]*B[1]+A[1]*B[3])%2,
            (A[2]*B[0]+A[3]*B[2])%2,
            (A[2]*B[1]+A[3]*B[3])%2)
I=(1,0,0,1)
def det(A):
    return (A[0]*A[3]-A[1]*A[2])%2
mats=list(product(range(2), repeat=4))
gl=[A for A in mats if det(A)==1]
solutions=[A for A in gl if add(add(mul(A,A),A),I)==(0,0,0,0)]
assert len(gl)==6
assert solutions==[(0,1,1,1),(1,1,1,0)]
P,Q=solutions
# Check the key lifted-matrix identity modulo 4.
P4=tuple(x%4 for x in P)
Q4=tuple(x%4 for x in Q)
D=tuple((2*P4[i]-2*Q4[i])%4 for i in range(4))
assert D==(2,0,0,2)
result={"gl2_f2_count":len(gl),"solutions":[list(A) for A in solutions],"lifted_difference_times_2_mod_4":list(D)}
print("RESULT: "+json.dumps(result,sort_keys=True))