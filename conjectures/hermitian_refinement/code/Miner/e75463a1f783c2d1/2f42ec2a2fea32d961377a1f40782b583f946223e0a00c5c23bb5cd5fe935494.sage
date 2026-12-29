import json
# Exact finite Smith-normal-form check for the asserted discriminant-group isomorphism.
# Ambient coordinates are (S:z:w:u) of lengths 6,6,8,5.
def vec(s=None,z=None,w=None,u=None):
    out=[0]*25
    if s is not None:
        for i,x in enumerate(s): out[i]=x
    if z is not None:
        for i,x in enumerate(z): out[6+i]=x
    if w is not None:
        for i,x in enumerate(w): out[12+i]=x
    if u is not None:
        for i,x in enumerate(u): out[20+i]=x
    return out

def f(z,w,u):
    F=[z[0]+z[1]+w[1]+w[3]+w[5]+w[7]+u[0],
       z[2]+z[3]+w[2]+w[3]+w[6]+w[7]+u[1],
       z[1]+z[3]+z[4]+w[4]+w[5]+w[6]+w[7]+u[2],
       u[3],u[4],0]
    return [x%2 for x in F]

# A basis of T=-D_6 + -A_7 + -2I_5.
tb=[]
for i in range(5):
    z=[0]*6; z[i]=1; z[i+1]=1
    tb.append((z,[0]*8,[0]*5))
z=[0]*6; z[5]=2
tb.append((z,[0]*8,[0]*5))
for i in range(7):
    w=[0]*8; w[i]=1; w[i+1]=-1
    tb.append(([0]*6,w,[0]*5))
for i in range(5):
    u=[0]*5; u[i]=1
    tb.append(([0]*6,[0]*8,u))
assert len(tb)==18

# Basis of N_f: (2e_j,0), together with a parity lift of each T basis vector.
rows=[]
for j in range(6):
    s=[0]*6; s[j]=2
    rows.append(vec(s=s))
for z,w,u in tb:
    rows.append(vec(s=f(z,w,u),z=z,w=w,u=u))
B=Matrix(QQ,rows)
assert B.rank()==24
Q=diagonal_matrix([-2]*6+[-1]*14+[-2]*5)
G0=B*Q*B.transpose()
assert all(x.denominator()==1 for x in G0.list())
assert all(G0[i,j]==G0[j,i] for i in range(24) for j in range(24))
G=Matrix(ZZ,G0)
assert abs(G.det())==2**28
DG,UG,VG=G.smith_form()
assert UG*G*VG==DG
invariants=[int(DG[i,i]) for i in range(24)]
assert invariants==[1]*10+[2]*2+[4]*10+[8]*2
assert abs(G.det())==2**28

# The fourteen ambient representatives, ordered H1..H5,X1..X5,E,D,C,C'.
gens=[]
names=[]
for i in range(5):
    s=[0]*6; s[i]=QQ(1)/2
    gens.append(vec(s=s)); names.append('H%d'%(i+1))
K=[{1,2},{3,4},{2,4,5},{},{}]
L=[{1,3,5,7},{1,2,5,6},{1,2,3,4},{},{}]
for i in range(1,6):
    s=[0]*6; s[i-1]=QQ(1)/4
    z=[0]*6
    for k in K[i-1]: z[k-1]=QQ(-1)/2
    w=[0]*8
    for l in L[i-1]:
        omega=[QQ(1) if r==l-1 else QQ(0) for r in range(8)]
        omega=[omega[r]-QQ(1)/8 for r in range(8)]
        for r in range(8):
            w[r] = w[r] - omega[r] / QQ(2)
    u=[0]*5; u[i-1]=QQ(-1)/4
    gens.append(vec(s=s,z=z,w=w,u=u)); names.append('X%d'%i)
z=[QQ(1)/2]*6
gens.append(vec(z=z)); names.append('E')
z=[0]*6; z[0]=1
gens.append(vec(z=z)); names.append('D')
s=[0]*6; s[5]=QQ(1)/4
gens.append(vec(s=s)); names.append('C')
w=[QQ(1) if r==0 else QQ(0) for r in range(8)]
w=[w[r]-QQ(1)/8 for r in range(8)]
gens.append(vec(w=w)); names.append("C'")
assert len(gens)==14
# Every coordinate is stored as an exact Sage integer or rational, never a float.
assert all(x.parent() in (ZZ, QQ) for v in gens for x in v)
# Independently check the w-block of each X_i against the definition.
for i in range(1,6):
    expected_w=[]
    for r in range(8):
        total=sum((QQ(1) if r==l-1 else QQ(0))-QQ(1)/8 for l in L[i-1])
        expected_w.append(-total/QQ(2))
    assert gens[4+i][12:20] == expected_w
# Check the remaining fractional representatives directly as well.
assert gens[10][6:12] == [QQ(1)/2]*6                 # E
assert gens[11][6:12] == [QQ(1),QQ(0),QQ(0),QQ(0),QQ(0),QQ(0)]  # D
assert gens[12][5] == QQ(1)/4                       # C
assert gens[13][12:20] == [QQ(7)/8]+[QQ(-1)/8]*7    # C'

# If v=cB and G=B Q B^T, then cG is the integral vector of pairings with
# the chosen N_f basis.  Thus A is Z^24 / (row space of G), and v represents
# the row cG modulo that row space.
cs=[]
Ys=[]
for name,v in zip(names,gens):
    ccol=B.transpose().solve_right(vector(QQ,v))
    c=vector(QQ,ccol)
    assert c*B==vector(QQ,v)
    d=c*G
    assert all(x.denominator()==1 for x in d)
    cs.append(c)
    Ys.append([int(x) for x in d])
Y=Matrix(ZZ,Ys)

# Check every defining relation of the source maps to zero.  A class cG is
# zero precisely when c is an integral vector (equivalently cG is in row(G)).
R=[]
for j in range(11):
    r=[0]*14; r[j]=4; R.append(r)
r=[0]*14; r[11]=2; R.append(r)
r=[0]*14; r[12]=8; R.append(r)
r=[0]*14; r[13]=8; R.append(r)
r=[0]*14; r[10]=2; r[2]=-2; R.append(r) # 2E-2H_3
R=Matrix(ZZ,R)
for r in R.rows():
    c=sum((ZZ(r[j])*cs[j] for j in range(14)),vector(QQ,[0]*24))
    assert all(x.denominator()==1 for x in c)
DR,UR,VR=R.smith_form()
assert UR*R*VR==DR
source_invariants=[int(DR[i,i]) for i in range(14)]
source_order=1
for x in source_invariants: source_order*=x
assert source_order==2**28

# The images generate A exactly when row(G)+row(Y)=Z^24.  Smith form detects
# this finite integer-lattice equality without enumerating group elements.
J=G.stack(Y)
DJ,UJ,VJ=J.smith_form()
assert UJ*J*VJ==DJ
assert J.rank()==24
assert all(DJ[i,i]==1 for i in range(24))

print('A SNF:',invariants)
print('source quotient SNF:',source_invariants)
print('source quotient order:',source_order)
print('all 15 source relations map to zero; images generate A')
result={'A_order':str(abs(G.det())),'source_order':str(source_order),
        'A_snf':invariants,'source_snf':source_invariants,
        'relations_checked':len(R.rows()),'generation_rank':int(J.rank())}
print('RESULT: '+json.dumps(result,sort_keys=True))