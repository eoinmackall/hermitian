import sage.all as S
from sympy.matrices.normalforms import smith_normal_form
from sympy import Matrix as SymMatrix
import json
ZZ=S.ZZ
I3=S.identity_matrix(ZZ,3)
A=S.matrix(ZZ,[[-1,-1,-1],[1,0,0],[0,1,0]])
v=S.matrix(ZZ,[1,1,1]).transpose()
u=S.matrix(ZZ,[-2,0,0]).transpose()
Z3=S.matrix(ZZ,3,1,[0,0,0])
# F = Z^3 + Z
XF=S.matrix(ZZ,4,4)
XF[0:3,0:3]=A; XF[0:3,3]=u; XF[3,3]=1
YF=S.matrix(ZZ,4,4)
YF[0:3,0:3]=I3; YF[0:3,3]=v; YF[3,3]=-1
# B = Z^3 + Z^3 + Z
AA=S.block_diagonal_matrix([A,A])
w=S.matrix(ZZ,6,1,[0,0,0]+[-2,0,0])
r=S.matrix(ZZ,6,1,[0,0,0]+[1,1,1])
XB=S.matrix(ZZ,7,7)
XB[0:6,0:6]=AA; XB[0:6,6]=w; XB[6,6]=1
YB=S.matrix(ZZ,7,7)
YB[0:6,0:6]=S.identity_matrix(ZZ,6); YB[0:6,6]=r; YB[6,6]=-1
# Exactness projection pi: B -> F, inclusion first three coordinates.
def projF(z):
    # z is 7 x 1
    out=S.matrix(ZZ,4,1)
    out[0:3,0]=z[3:6,0]; out[3,0]=z[6,0]
    return out
# checks module relations and equivariance on all coordinate vectors
assert A**4==I3
assert sum([A**i for i in range(4)])*u==S.matrix(ZZ,3,1)
assert (A-S.identity_matrix(ZZ,3))*v==2*u
assert XF**4==S.identity_matrix(ZZ,4) and YF**2==S.identity_matrix(ZZ,4) and XF*YF==YF*XF
assert AA**4==S.identity_matrix(ZZ,6)
assert sum([AA**i for i in range(4)])*w==S.matrix(ZZ,6,1)
assert (AA-S.identity_matrix(ZZ,6))*r==2*w
assert XB**4==S.identity_matrix(ZZ,7) and YB**2==S.identity_matrix(ZZ,7) and XB*YB==YB*XB
for j in range(7):
    e=S.matrix(ZZ,7,1); e[j,0]=1
    assert projF(XB*e)==XF*projF(e)
    assert projF(YB*e)==YF*projF(e)
# inclusion J -> B and J -> F checks on basis
for j in range(3):
    ej=S.matrix(ZZ,3,1); ej[j,0]=1
    eb=S.matrix(ZZ,7,1); eb[j,0]=1
    expected=S.matrix(ZZ,7,1); expected[0:3,0]=A[:,j]
    assert XB*eb==expected
    assert YB*eb==eb
# F^G=0: simultaneously fixed vectors are zero.
FF=S.matrix(ZZ,8,4)
FF[0:4,0:4]=XF-S.identity_matrix(ZZ,4)
FF[4:8,0:4]=YF-S.identity_matrix(ZZ,4)
assert FF.right_kernel_matrix().nrows()==0
JK=S.matrix(ZZ,3,3); JK[0:3,0:3]=A-S.identity_matrix(ZZ,3)
assert JK.right_kernel_matrix().nrows()==0
# cocycle/h1 coordinate machinery
def cocycle_data(X,Y):
    n=X.nrows()
    Q=S.matrix(ZZ,3*n,2*n)
    N=sum([X**i for i in range(4)])
    Q[0:n,0:n]=N
    Q[n:2*n,n:2*n]=S.identity_matrix(ZZ,n)+Y
    Q[2*n:3*n,0:n]=S.identity_matrix(ZZ,n)-Y
    Q[2*n:3*n,n:2*n]=X-S.identity_matrix(ZZ,n)
    C=S.matrix(ZZ,2*n,n)
    C[0:n,:]=X-S.identity_matrix(ZZ,n)
    C[n:2*n,:]=Y-S.identity_matrix(ZZ,n)
    assert Q*C==S.matrix(ZZ,3*n,n)
    P=Q.right_kernel_matrix().transpose()
    k=P.ncols()
    assert P.nrows()==2*n
    # P's columns are an integral basis of ker Q
    assert Q*P==S.matrix(ZZ,3*n,k)
    Rel=S.matrix(ZZ,k,n)
    for j in range(n):
        coords=P.solve_right(C[:,j])
        assert P*coords==C[:,j]
        Rel[:,j]=coords
    return Q,C,P,Rel

def snf_diag(M):
    D=smith_normal_form(SymMatrix(M.nrows(),M.ncols(),M.list()))
    return [int(D[i,i]) for i in range(min(D.rows,D.cols))]

QF,CF,PF,RelF=cocycle_data(XF,YF)
QB,CB,PB,RelB=cocycle_data(XB,YB)
dF=snf_diag(RelF); dB=snf_diag(RelB)
# projection on cycle coordinates
def proj_F_vector(z):
    out=S.matrix(ZZ,8,1)
    out[0:3,0]=z[3:6,0]; out[3,0]=z[6,0]
    out[4:7,0]=z[10:13,0]; out[7,0]=z[13,0]
    return out
kF=PF.ncols(); kB=PB.ncols()
M=S.matrix(ZZ,kF,kB)
for j in range(kB):
    vec=proj_F_vector(PB[:,j])
    assert QF*vec==S.matrix(ZZ,12,1)
    coords=PF.solve_right(vec)
    assert PF*coords==vec
    M[:,j]=coords
# induced image plus relations must be all of Z^kF
combined=S.matrix(ZZ,kF,RelF.ncols()+M.ncols())
combined[:,0:RelF.ncols()]=RelF
combined[:,RelF.ncols():]=M
dCombined=snf_diag(combined)
# rank of combined must be kF and every invariant factor 1
assert len(dCombined)==kF and all(d==1 for d in dCombined)
# H1(F)=Z/4, H1(B)=(Z/4)^2
assert sorted([d for d in dF if d!=1])==[4]
assert sorted([d for d in dB if d!=1])==[4,4]
# Also check no free part: number of invariant factors equals rank of domain? SNF cokernel free rank = k-rank(M)
# rank via echelon over QQ
rankF=S.matrix(QQ,RelF.nrows(),RelF.ncols(),RelF.list()).rank()
rankB=S.matrix(QQ,RelB.nrows(),RelB.ncols(),RelB.list()).rank()
assert rankF==kF and rankB==kB
result={'kF':int(kF),'kB':int(kB),'snf_F':dF,'snf_B':dB,'snf_combined':dCombined,
        'rankF':int(rankF),'rankB':int(rankB),'FG_dimension':int(FF.right_kernel_matrix().nrows()),'JK_dimension':int(JK.right_kernel_matrix().nrows()),
        'relations_B_shape':[RelB.nrows(),RelB.ncols()],
        'relations_F_shape':[RelF.nrows(),RelF.ncols()]}
print('RESULT: '+json.dumps(result,sort_keys=True))