import json, itertools

G = [
 [0,4,0,0,0,0],
 [4,-4,0,0,0,2],
 [0,0,-4,0,0,-2],
 [0,0,0,-4,0,-2],
 [0,0,0,0,4,2],
 [0,2,-2,-2,2,0],
]
# Columns are f,H,w1,w2,w3,w4 in the old basis e1,...,e6.
P = [
 [1,4,1,0,0,0],
 [0,1,0,0,0,0],
 [0,1,1,0,0,0],
 [0,0,0,1,0,0],
 [0,0,0,0,1,0],
 [0,0,0,0,0,1],
]
target = [
 [0,4,0,0,0,0],
 [4,24,0,0,0,0],
 [0,0,-4,0,0,-2],
 [0,0,0,-4,0,-2],
 [0,0,0,0,4,2],
 [0,0,-2,-2,2,0],
]
def matmul(A,B):
    return [[sum(A[i][k]*B[k][j] for k in range(len(B))) for j in range(len(B[0]))] for i in range(len(A))]
def transpose(A):
    return [list(row) for row in zip(*A)]
def det(A):
    n=len(A)
    total=0
    for p in itertools.permutations(range(n)):
        inversions=sum(p[i]>p[j] for i in range(n) for j in range(i+1,n))
        prod=1
        for i in range(n): prod *= A[i][p[i]]
        total += (-1 if inversions%2 else 1)*prod
    return total
computed = matmul(transpose(P), matmul(G,P))
assert det(P) == 1
assert computed == target, (computed,target)
# Also check the inverse integrally by verifying P * adjugate-style integer inverse via row reduction is unnecessary:
# det(P)=1 over Z already makes P in GL_6(Z).
result = {"det_P": det(P), "computed_gram": computed, "target_gram": target, "all_checks_passed": True}
print("RESULT: " + json.dumps(result, sort_keys=True))