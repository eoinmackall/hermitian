import json
# Exact finite certificate over GF(2). Basis indices are (j,k), j=1..6, k=0..3.
pairs=[(1,0),(0,1),(1,1),(1,2),(1,3),(2,1)]
def x(j,k): return 1 << (4*(j-1)+(k%4))
def dual(j,k): return x(j,k)
def A(j,k):
    alpha,beta=pairs[j-1]
    return x(j,k+alpha)^x(j,k)       # pi((a-1)x) = pi(ax)+pi(x) mod 2
def C(j,k):
    alpha,beta=pairs[j-1]
    return x(j,k+2*beta)^x(j,k)
def sum_x(j):
    ans=0
    for k in range(4): ans ^= x(j,k)
    return ans
names=['z1','z3','z4','z5','z2,0','z2,1','z6,0','z6,1']
# Values z(a),z(c), represented by bitmasks of the 24 basis elements.
zs=[(0,sum_x(1)),(0,sum_x(3)),(0,sum_x(4)),(0,sum_x(5)),
    (x(2,0)^x(2,2),0),(x(2,1)^x(2,3),0),
    (x(6,0)^x(6,2),0),(x(6,1)^x(6,3),0)]
# The eight explicit pairs of maps. A mask with bits in positions 0..23 is phi;
# bits 24..47 (represented separately below as psi) are psi.
tests=[(0,dual(1,0)),
       (dual(3,1)^dual(3,2),dual(3,0)),
       (0,dual(4,0)),
       (dual(5,1)^dual(5,2),dual(5,0)),
       (dual(2,0),0),(dual(2,1),0),
       (dual(6,0),dual(6,0)),(dual(6,1),dual(6,1))]
def parity(n): return n.bit_count()&1
# Check the required relation on every basis vector x_{j,k}; linearity then gives it for all v.
for phi,psi in tests:
    for j in range(1,7):
        for k in range(4):
            assert parity(phi&A(j,k)) ^ parity(psi&C(j,k)) == 0
# Check that the 8x8 evaluation matrix is the identity.
evaluation=[]
for za,zc in zs:
    evaluation.append([parity(phi&za)^parity(psi&zc) for phi,psi in tests])
for i in range(8):
    for j in range(8):
        assert evaluation[i][j] == int(i==j)
# Directly verify the target for every nonempty subset I: choose its first cocycle,
# and use the corresponding test pair.
subset_count=0
for subset in range(1,1<<8):
    chosen=next(i for i in range(8) if (subset>>i)&1)
    phi,psi=tests[chosen]
    for j in range(1,7):
        for k in range(4):
            assert parity(phi&A(j,k)) ^ parity(psi&C(j,k)) == 0
    total=0
    for i in range(8):
        if (subset>>i)&1:
            za,zc=zs[i]
            total ^= parity(phi&za)^parity(psi&zc)
    assert total==1
    subset_count+=1
assert subset_count==255
print('Verified 8 relation pairs, identity evaluation matrix, and all 255 nonempty subsets.')
print('RESULT: '+json.dumps({'verified_subsets':subset_count,'evaluation_matrix_identity':True}))
