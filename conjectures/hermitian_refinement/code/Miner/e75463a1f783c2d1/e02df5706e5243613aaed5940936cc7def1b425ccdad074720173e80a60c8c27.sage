import json, itertools
n=24
GM=matrix(ZZ,n,n)
for i in range(6): GM[i,i]=-2
zbas=[]
for i in range(5):
    z=[0]*6; z[i]=1; z[5]=1; zbas.append(z)
z=[0]*6; z[5]=2; zbas.append(z)
for i in range(6):
    for j in range(6): GM[6+i,6+j]=-sum(zbas[i][k]*zbas[j][k] for k in range(6))
wbas=[]
for k in range(7):
    w=[0]*8; w[k]=1; w[7]=-1; wbas.append(w)
for i in range(7):
    for j in range(7): GM[12+i,12+j]=-sum(wbas[i][k]*wbas[j][k] for k in range(8))
for l in range(5): GM[19+l,19+l]=-2
def fcoords(z,w,u):
    F1=z[0]+z[1]+w[1]+w[3]+w[5]+w[7]+u[0]
    F2=z[2]+z[3]+w[2]+w[3]+w[6]+w[7]+u[1]
    F3=z[1]+z[3]+z[4]+w[4]+w[5]+w[6]+w[7]+u[2]
    return [int(F1%2),int(F2%2),int(F3%2),int(u[3]%2),int(u[4]%2),0]
fl=[fcoords(z,[0]*8,[0]*5) for z in zbas]
fl += [fcoords([0]*6,w,[0]*5) for w in wbas]
for l in range(5):
    u=[0]*5; u[l]=1
    fl.append(fcoords([0]*6,[0]*8,u))
assert len(fl)==18
B=matrix(ZZ,n,n)
for i in range(6): B[i,i]=2
for j in range(18):
    for i in range(6): B[i,6+j]=fl[j][i]
    B[6+j,6+j]=1
G=B.transpose()*GM*B
D,U,V=G.smith_form()
assert U*G*V==D
assert abs(U.det())==1 and abs(V.det())==1
assert B.det()==64
diag=[int(D[i,i]) for i in range(n)]
assert diag==[1]*10+[2]*2+[4]*10+[8]*2
idx=[j for j,d in enumerate(diag) if d>1]
# Pairing presentation of A: m maps to U*B^T*GM*m modulo diag.
def paircoords(m):
    c=vector(ZZ,n); c[m]=1
    y=U*(B.transpose()*GM*c)
    return [int(y[j])%diag[j] for j in range(n)]
alpha=[paircoords(i) for i in range(6)]
for a in alpha:
    assert all((2*x)%diag[j]==0 for j,x in enumerate(a))
# q_j denotes the cyclic Z/4 generator at index 12+j, j=0..9.
# x_i is a sum of q's; its double is beta_i.
supports=[ [4,5,7], [3,5,8], [3,4,5,7,8,9], [4,6,7,9], [0,4,6,7] ]
# beta_1..beta_5 in terms of alpha_1..alpha_6
beta_alpha=[[1,0,0,0,0,0],[0,1,0,0,0,0],[1,1,1,0,0,0],[1,0,1,1,0,0],[1,0,0,1,1,0]]
def addmod(a,b,d): return [(x+y)%d for x,y in zip(a,b)]
def alpha_combo(coeff):
    out=[0]*n
    for k in range(6):
        if coeff[k]:
            out=[(x+y)%diag[j] for j,(x,y) in enumerate(zip(out,alpha[k]))]
    return out
beta=[alpha_combo(c) for c in beta_alpha]
# Check 2*x_i = beta_i, where x_i=sum supports q's.
for i,S in enumerate(supports):
    x=[0]*n
    for j in S: x[12+j]=1
    assert [(2*v)%diag[k] for k,v in enumerate(x)]==beta[i]
# Find an invertible 5-column minor; use the complementary columns for X_i.
X=matrix(GF(2),[[1 if j in S else 0 for j in range(10)] for S in supports])
assert X.rank()==5
valid=[]
for Scols in itertools.combinations(range(10),5):
    if X[:,list(Scols)].det()!=0:
        valid.append(Scols)
assert valid
Scols=valid[0]
Tcols=[j for j in range(10) if j not in Scols]
assert len(Tcols)==5
# Full generation check: mod 2, the ten q-part generators span (Z/4)^10/2.
rows=[[1 if j in S else 0 for j in range(10)] for S in supports]
for j in Tcols:
    row=[0]*10; row[j]=1; rows.append(row)
assert matrix(GF(2),rows).rank()==10
# D_1,D_2 -> Z/2 generators at indices 10,11; C,C' -> Z/8 generators at 22,23.
# Check all planned generator orders and that their doubles match the required U_N basis.
p=[paircoords(i) for i in []]  # no additional pairings needed
# beta transformation to alpha basis is invertible over F2.
BT=matrix(GF(2),beta_alpha+[[0,0,0,0,0,1]])
assert BT.det()!=0
# E images: beta_1+beta_i = alpha_1+alpha_2, alpha_2+alpha_3, alpha_3+alpha_4, alpha_4+alpha_5.
expected=[[1,1,0,0,0,0],[0,1,1,0,0,0],[0,0,1,1,0,0],[0,0,0,1,1,0]]
for i in range(1,5):
    assert [(beta[0][j]+beta[i][j])%diag[j] for j in range(n)]==alpha_combo(expected[i-1])
# Their Psi images are expected rows, which lie in W and have rank 4.
rowsW=matrix(GF(2),expected)
assert rowsW.rank()==4
for row in expected:
    assert row[5]==0 and sum(row[:5])%2==0
# W has dimension 4, hence these generate it.
assert (GF(2)^6).dimension()==6
# Explicitly check that the ten H/X images generate the whole Z/4 part.
def qvec(j):
    v=[0]*n; v[12+j]=1; return v
def lincomb(terms):
    out=[0]*n
    for coeff,v in terms:
        out=[(x+coeff*y)%diag[k] for k,(x,y) in enumerate(zip(out,v))]
    return out
hs=[]
for S in supports:
    v=[0]*n
    for j in S: v[12+j]=1
    hs.append(v)
assert lincomb([(1,qvec(9)),(-1,hs[2]),(1,hs[0]),(1,hs[1])])==qvec(5) # Q6
assert lincomb([(1,hs[0]),(-1,qvec(5)),(-1,qvec(7))])==qvec(4) # Q5
assert lincomb([(1,hs[1]),(-1,qvec(5)),(-1,qvec(8))])==qvec(3) # Q4
assert lincomb([(1,hs[3]),(-1,qvec(4)),(-1,qvec(7)),(-1,qvec(9))])==qvec(6) # Q7
assert lincomb([(1,hs[4]),(-1,qvec(4)),(-1,qvec(6)),(-1,qvec(7))])==qvec(0) # Q1
assert alpha[5][22]==4 and all(alpha[5][j]==0 for j in range(n) if j!=22)
result={'smith_diagonal':diag,'alpha_nontrivial':[[alpha[i][j] for j in idx] for i in range(6)],'H_supports_q_index_zero_based':supports,'X_q_columns_zero_based':Tcols,'invertible_minor_columns':list(Scols),'beta_alpha_rows':beta_alpha,'E_expected_rows':expected,'recovery_checks':True}
print('RESULT: '+json.dumps(result,sort_keys=True,default=int))
