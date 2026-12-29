import itertools, json
names=['D1','D2']+[f'H{i}' for i in range(1,6)]+[f'2X{i}' for i in range(1,6)]+['2C',"4C'"]
idx={n:i for i,n in enumerate(names)}
def mask(terms):
    m=0
    for n in terms:m^=1<<idx[n]
    return m
def emask(coords):
    m=0
    for e in coords:m^=1<<(e-1)
    return m
A3=emask([1,2,4,5]); A4=emask([1,2,3,5]); E36=emask([3,6])
P={}
for a,b,c in itertools.product([0,1],repeat=3):
    p=(a*A3)^(b*A4)^(c*E36)
    P[p]=(a,b,c)
assert len(P)==8
Js=[J for J in itertools.combinations(range(1,7),4) if emask(J) in P]
Is=[I for r in range(6) for I in itertools.combinations(range(1,6),r) if emask(I) in P]
assert Js==[(1,2,3,5),(1,2,4,5),(1,2,5,6)]
assert Is==[(),(3,4),(1,2,3,5),(1,2,4,5)]
I0={(1,2,3,4),(1,2,3,5)}
T={}
for J in Js:
  for I in Is:
    terms=[f'H{j}' for j in J if j<=5]
    if 6 in J:terms.append('2C')
    for k in I:terms += [f'H{k}',f'2X{k}']
    if I in I0:terms.append("4C'")
    if 3 in I:terms.append('D1')
    T[J,I]=mask(terms)
J1,J2,J3=Js
I1,I2,I3,I4=Is
g=[T[J1,I1],T[J1,I2],T[J1,I3],T[J1,I4],T[J2,I1],T[J3,I1]]
expected_g=[
 mask(['H1','H2','H3','H5']),
 mask(['D1','H1','H2','H4','H5','2X3','2X4']),
 mask(['D1','2X1','2X2','2X3','2X5',"4C'"]),
 mask(['H3','H4','2X1','2X2','2X4','2X5']),
 mask(['H1','H2','H4','H5']),
 mask(['H1','H2','H5','2C'])]
assert g==expected_g
# Every one of the 12 generators is in the span of these six.
expected_rows=[
 [g[0],g[1],g[2],g[3]],
 [g[4],g[0]^g[1]^g[4],g[0]^g[2]^g[4],g[0]^g[3]^g[4]],
 [g[5],g[0]^g[1]^g[5],g[0]^g[2]^g[5],g[0]^g[3]^g[5]]]
for row,J in zip(expected_rows,Js):
    for i,I in enumerate(Is):
        assert T[J,I]==row[i], (J,I)
# Row reduction of the minor in columns D1,H1,H3,H4,2X1,4C'.
def getcoords(m,columns):return [(m>>idx[n])&1 for n in columns]
columns=['D1','H1','H3','H4','2X1',"4C'"]
M=[getcoords(x,columns) for x in g]
N=[[1,1,0,1,0,0],[0,1,1,0,0,0],[0,0,1,1,1,1],[0,0,0,1,1,1],[0,0,0,0,1,1],[0,0,0,0,0,1]]
A=[r[:] for r in M]
def add(i,j):A[i]=[(x+y)%2 for x,y in zip(A[i],A[j])]
A[0],A[1]=A[1],A[0]
add(2,0)
for i in [2,4,5]:add(i,1)
for i in [3,4,5]:add(i,2)
A=[A[0],A[1],A[2],A[5],A[4],A[3]]
assert A==N
# Full 6 by 6 determinant over F2 via permutation enumeration.
det=0
for p in itertools.permutations(range(6)):
    prod=1
    for i in range(6):prod&=M[i][p[i]]
    det^=prod
assert det==1
print('RESULT: '+json.dumps({'admissible_J':Js,'admissible_I':Is,'all_12_in_span_of_six':True,'minor_determinant':det,'rank':6},sort_keys=True))