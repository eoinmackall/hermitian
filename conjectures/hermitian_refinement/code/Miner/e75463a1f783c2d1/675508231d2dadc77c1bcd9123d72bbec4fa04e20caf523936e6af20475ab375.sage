import json
G=matrix(ZZ,[[0,4,0,0,0,0],[4,-4,0,0,0,2],[0,0,-4,0,0,-2],[0,0,0,-4,0,-2],[0,0,0,0,4,2],[0,2,-2,-2,2,0]])
C=matrix(ZZ,[[2,1,1,1,1,-2],[1,0,0,0,0,0],[1,0,0,1,1,-2],[1,0,1,0,1,-2],[1,0,1,1,2,-2],[-2,0,-2,-2,-2,4]])
assert G*C==4*identity_matrix(ZZ,6)
assert C==4*G.inverse()
assert all(int(C[i,i])%2==0 for i in range(6))
# Exact check of the claimed half-integrality on a finite sample; the proof uses the diagonal parity above.
from itertools import product
for z0 in product(range(-2,3),repeat=6):
    z=vector(ZZ,z0)
    q=vector(QQ,z)*G.inverse()*vector(QQ,z)
    assert (2*q).denominator()==1
# The generator coset in the -A_3 summand has dual representative a=(3,-1,-1,-1)/4.
a=vector(QQ,[Rational(3,4) if False else QQ(3)/QQ(4),-QQ(1)/QQ(4),-QQ(1)/QQ(4),-QQ(1)/QQ(4)])
assert sum(int(4*a[i]) for i in range(4))==0
norm=sum(a[i]*a[i] for i in range(4))
assert norm==QQ(3)/QQ(4)
# -3/4 is not a half-integer modulo 2Z: (-3/4-k/2)/2 is never integral.
for k in range(4):
    assert not (((-norm)-QQ(k)/QQ(2))/QQ(2)).denominator()==1
result={'inverse_identity':'G*C=4I','diagonal_C_even':True,'sampled_vectors':int(5**6),'a4_sum':str(sum(4*a[i] for i in range(4))),'A3_dual_norm':str(norm)}
print('RESULT: '+json.dumps(result,sort_keys=True))