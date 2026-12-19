import sage.all as sage
import json
Z=sage.ZZ; Q=sage.QQ
G=sage.Matrix(Z,[[4,6,0,0],[6,4,6,4],[0,6,4,0],[0,4,0,0]])
B=sage.Matrix(Z,[[1,0,-1,0],[1,0,1,-3],[0,1,0,-1]])
# B rows lie in T and are a saturated integral basis (gcd of maximal minors is 1).
assert all((B[i]*G[:,1])[0]==0 for i in range(3))
minors=[abs(B[:,list(inds)].det()) for inds in sage.Combinations(range(4),3)]
assert sage.gcd(minors)==1
H=B*G*B.T
assert H==sage.matrix(Z,[[8,0,0],[0,8,0],[0,0,-4]])
# Project e1,e3,e4 orthogonally along e2 and express them in the B-basis.
e=[sage.vector(Z,[1 if i==j else 0 for i in range(4)]) for j in range(4)]
def proj(x):
    return x-((x*G[:,1])[0]/4)*e[1]
p=[proj(e[i]) for i in [0,2,3]]
Qc=sage.Matrix(Q,[[Q(1)/2,Q(1)/2,-Q(3)/2],[-Q(1)/2,Q(1)/2,-Q(3)/2],[0,0,-1]])
for i in range(3):
    assert list(Qc[i]*B.change_ring(Q))==list(p[i].change_ring(Q))
# D diagonalizes the Gram matrix; expressing P in the corresponding dual basis gives R.
D=sage.matrix(Q,[[Q(1)/8,0,0],[0,Q(1)/8,0],[0,0,-Q(1)/4]])
R=Qc*D.inverse()
R=R.change_ring(Z)
assert R==sage.Matrix(Z,[[4,4,6],[-4,4,6],[0,0,4]])
# Explicit Smith normal form verification.
S=sage.Matrix(Z,[[2,0,0],[0,8,0],[0,0,8]])
U=sage.Matrix(Z,[[1,0,0],[-1,1,0],[-2,0,1]])
V=sage.Matrix(Z,[[0,-1,0],[-1,1,-3],[1,0,2]])
assert U*R*V==S
assert abs(int(U.det()))==1 and abs(int(V.det()))==1
assert abs(int(R.det()))==128
result={'T_gram':[[int(H[i,j]) for j in range(3)] for i in range(3)],'P_in_Tstar_basis':[[int(R[i,j]) for j in range(3)] for i in range(3)],'snf_diagonal':[int(S[i,i]) for i in range(3)],'determinant':int(R.det())}
print('RESULT: '+json.dumps(result,sort_keys=True))
