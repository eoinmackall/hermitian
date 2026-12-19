import json

G = [[4,4,2,2],[4,0,0,0],[2,0,4,0],[2,0,0,4]]
H = [[4,6,0,0],[6,4,6,4],[0,6,4,0],[0,4,0,0]]
# Columns are the coefficients of a-b+d, 4a-4b+c+2d, -a+c, -2a+b.
C = [[1,4,-1,-2],[-1,-4,0,1],[0,1,1,0],[1,2,0,0]]

def matmul(A,B):
    return [[sum(A[i][k]*B[k][j] for k in range(len(B))) for j in range(len(B[0]))] for i in range(len(A))]

def transpose(A):
    return [list(row) for row in zip(*A)]

def det(A):
    if len(A) == 1:
        return A[0][0]
    total = 0
    for j in range(len(A)):
        minor = [row[:j]+row[j+1:] for row in A[1:]]
        total += (-1 if j % 2 else 1)*A[0][j]*det(minor)
    return total

newGram = matmul(matmul(transpose(C),G),C)
detC = det(C)
assert detC == -1, detC
assert newGram == H, (newGram,H)
vectors = [[1,-1,0,1],[4,-4,1,2],[-1,0,1,0],[-2,1,0,0]]
assert [[C[i][j] for i in range(4)] for j in range(4)] == vectors
print("RESULT: " + json.dumps({"detC":detC,"newGram":newGram,"targetGram":H,"columns_match":True},sort_keys=True))