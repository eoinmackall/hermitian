import json
J=[{2,3,4,5},{1,3,4,5},{2,3,4,6},{1,3,4,6},{1,2,5,6}]
I=[J[0],J[1]]
N0=[{1,2,3,4},{1,2,3,5}]
comps=['D1','D2']+[f'H{i}' for i in range(1,6)]+[f'2X{i}' for i in range(1,6)]+['2C',"4C'"]
idx={c:i for i,c in enumerate(comps)}
def t(r,s):
    v=[0]*len(comps)
    def add(c): v[idx[c]]^=1
    for j in sorted(J[r] & set(range(1,6))): add(f'H{j}')
    if 6 in J[r]: add('2C')
    for k in sorted(I[s]):
        add(f'H{k}'); add(f'2X{k}')
    if I[s] in N0: add("4C'")
    if 3 in I[s]: add('D1')
    return v
T={(r,s):t(r,s) for r in range(5) for s in range(2)}
R=[[(0,0),(0,1),(1,0),(1,1)],[(2,0),(2,1),(3,0),(3,1)],[(2,0),(2,1),(4,0),(4,1)],[(0,0),(1,0),(2,0),(3,0)],[(0,0),(1,1),(2,0),(3,1)]]
pairs=[(r,s) for r in range(5) for s in range(2)]
A=[[T[p][i] for p in pairs] for i in range(len(comps))]
def rref_nullspace(A,n):
    M=[row[:] for row in A]; piv=[]; row=0
    for col in range(n):
        q=next((q for q in range(row,len(M)) if M[q][col]),None)
        if q is None: continue
        M[row],M[q]=M[q],M[row]
        for q in range(len(M)):
            if q!=row and M[q][col]: M[q]=[a^b for a,b in zip(M[q],M[row])]
        piv.append(col); row+=1
        if row==len(M): break
    free=[c for c in range(n) if c not in piv]
    ns=[]
    for f in free:
        v=[0]*n; v[f]=1
        for rr,c in enumerate(piv):
            if M[rr][f]: v[c]=1
        ns.append(v)
    return ns,piv,M
def rank(A):
    if not A:return 0
    M=[list(map(int,row)) for row in A]; rr=0
    for c in range(len(M[0])):
        q=next((q for q in range(rr,len(M)) if M[q][c]),None)
        if q is None:continue
        M[rr],M[q]=M[q],M[rr]
        for q in range(len(M)):
            if q!=rr and M[q][c]:M[q]=[a^b for a,b in zip(M[q],M[rr])]
        rr+=1
        if rr==len(M):break
    return rr
ns,piv,M=rref_nullspace(A,len(pairs))
RV=[]
for rel in R:
    v=[0]*len(pairs)
    for p in rel:v[pairs.index(p)]=1
    RV.append(v)
sol=[]
for mask in range(1<<len(pairs)):
    v=[(mask>>k)&1 for k in range(len(pairs))]
    if all(sum(A[i][k]*v[k] for k in range(len(pairs)))%2==0 for i in range(len(A))):sol.append(v)
span=[]
for mask in range(1<<len(RV)):
    v=[0]*len(pairs)
    for k in range(len(RV)):
        if (mask>>k)&1:v=[a^b for a,b in zip(v,RV[k])]
    span.append(v)
relations_zero=[]
for rel in R:
    relations_zero.append(all(sum(T[p][i] for p in rel)%2==0 for i in range(len(comps))))
print('pairs',pairs)
print('rank',len(piv),'nullity',len(ns))
print('nullspace basis',ns)
print('claimed vectors',RV)
print('claimed rank',rank(RV))
print('num solutions',len(sol),'num span',len(span),'sets equal',set(map(tuple,sol))==set(map(tuple,span)))
print('relations_zero',relations_zero)
assert all(relations_zero)
assert len(sol)==len(span)
assert set(map(tuple,sol))==set(map(tuple,span))
print('RESULT: '+json.dumps({'rank':len(piv),'nullity':len(ns),'solutions':len(sol),'equal':True,'relations_zero':relations_zero}))
