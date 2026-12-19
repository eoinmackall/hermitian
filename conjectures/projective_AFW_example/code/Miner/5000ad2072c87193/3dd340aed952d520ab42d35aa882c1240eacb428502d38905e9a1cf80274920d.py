import json, random
from fractions import Fraction as Fr

def zeros(n,m): return [[Fr(0) for _ in range(m)] for _ in range(n)]
def ident(n): return [[Fr(i==j) for j in range(n)] for i in range(n)]
def mmul(A,B):
    n=len(A); m=len(B[0]); k=len(B)
    return [[sum(A[i][t]*B[t][j] for t in range(k)) for j in range(m)] for i in range(n)]

def check(n,r,rp,seed):
    rnd=random.Random(seed)
    def randmat(): return [[Fr(rnd.randint(-3,3)) for _ in range(n)] for _ in range(n)]
    e=E11=zeros(n,n); e[0][0]=Fr(1)
    def elem(): return tuple(tuple(Fr(rnd.randint(-4,4)) for _ in range(n)) for _ in range(r))
    def elemMe(): return tuple(tuple(Fr(rnd.randint(-4,4)) if j==0 else Fr(0) for j in range(n)) for i in range(r))
    ok={}
    # right S-module axioms on M=(eS)^r
    good=True
    for _ in range(20):
        v=elem(); g=randmat(); h=randmat()
        vh=tuple(tuple(mmul([list(vi)],g)[0]) for vi in v)
        vhh=tuple(tuple(mmul([list(vi)],h)[0]) for vi in vh)
        gh=mmul(g,h)
        vgh=tuple(tuple(mmul([list(vi)],gh)[0]) for vi in v)
        if vhh!=vgh: good=False
        if tuple(tuple(mmul([list(vi)],ident(n))[0]) for vi in v)!=tuple(v): good=False
        # (v.e) has support in column 0 and (v.e).g depends only on first row of g
        ve=tuple(tuple(v[i][j] if j==0 else Fr(0) for j in range(n)) for i in range(r))
        g2=[row[:] for row in g]
        for i in range(1,n):
            for j in range(n): g2[i][j]=Fr(0)
            g2[i][i]=Fr(1)
        a1=tuple(tuple(mmul([list(vi)],g)[0]) for vi in ve)
        a2=tuple(tuple(mmul([list(vi)],g2)[0]) for vi in ve)
        if a1!=a2: good=False
    ok['module_axioms']=good
    def phi(x,w): return tuple(tuple(x[i][0]*w[j] for j in range(n)) for i in range(r))
    good=True
    for _ in range(20):
        x=elemMe(); w=tuple(Fr(rnd.randint(-4,4)) for _ in range(n)); c=Fr(rnd.randint(-3,3))
        xr=tuple(tuple(x[i][0]*c if j==0 else Fr(0) for j in range(n)) for i in range(r))
        if phi(xr,w)!=phi(x,tuple(c*wj for wj in w)): good=False
    ok['balanced']=good
    good=True; badex=None
    for _ in range(20):
        x=elemMe(); w=tuple(Fr(rnd.randint(-4,4)) for _ in range(n)); g=randmat()
        wg=tuple(mmul([list(w)],g)[0])
        lhs=phi(x,wg)
        rhs=tuple(tuple(mmul([list(vi)],g)[0]) for vi in phi(x,w))
        if lhs!=rhs:
            good=False; badex=(x,w,g,lhs,rhs)
    ok['S_linear']=good
    ok['S_linear_example']=[str(badex)] if badex else None
    def psi(v):
        acc=[[Fr(0)]*n for _ in range(r)]
        for j in range(n):
            x=tuple(tuple(v[i][j] if k==0 else Fr(0) for k in range(n)) for i in range(r))
            w=tuple(Fr(k==j) for k in range(n))
            p=phi(x,w)
            for i in range(r):
                for t in range(n): acc[i][t]+=p[i][t]
        return tuple(tuple(row) for row in acc)
    good=True
    for _ in range(30):
        v=elem()
        if psi(v)!=tuple(v): good=False
        x=elemMe(); w=tuple(Fr(rnd.randint(-4,4)) for _ in range(n))
        p=phi(x,w)
        if psi(p)!=p: good=False
    ok['inverse']=good
    # Hom_S(eS,P) for P=(eS)^rp : unknowns T[i][t] for i in range(rp*n), t in range(n)
    dimP=rp*n; unknowns=dimP*n
    basisS=[]
    for a in range(n):
        for bb in range(n):
            g=zeros(n,n); g[a][bb]=Fr(1); basisS.append(g)
    rows=[]; rhs=[]
    for j in range(n):
        for g in basisS:
            ejg=[g[j][k] for k in range(n)]      # e_j * g  (row vector)
            for irow in range(rp):
                for k in range(n):
                    row=[Fr(0)]*unknowns
                    for t in range(n):
                        row[(irow*n+k)*n+t]+=ejg[t]      # (f(e_j g))[irow][k]
                    for l in range(n):
                        row[(irow*n+l)*n+j]-=g[l][k]     # (f(e_j).g)[irow][k]
                    rows.append(row); rhs.append(Fr(0))
    A=[r_[:] for r_ in rows]; b=rhs[:]
    piv=[]; ridx=0
    for c in range(unknowns):
        pr=None
        for rr in range(ridx,len(A)):
            if A[rr][c]!=0: pr=rr; break
        if pr is None: continue
        A[ridx],A[pr]=A[pr],A[ridx]; b[ridx],b[pr]=b[pr],b[ridx]
        pv=A[ridx][c]; A[ridx]=[x/pv for x in A[ridx]]; b[ridx]=b[ridx]/pv
        for rr in range(len(A)):
            if rr!=ridx and A[rr][c]!=0:
                fct=A[rr][c]
                A[rr]=[A[rr][cc]-fct*A[ridx][cc] for cc in range(unknowns)]
                b[rr]=b[rr]-fct*b[ridx]
        piv.append(c); ridx+=1
    consistent=all(not(all(x==0 for x in A[i]) and b[i]!=0) for i in range(len(A)))
    dimHom=unknowns-len(piv)
    ok['consistent']=consistent
    ok['Hom_dim']=dimHom
    ok['Hom_dim_ok']=(dimHom==rp)
    free=[c for c in range(unknowns) if c not in piv]
    sols=[]
    for fc in free:
        sol=[Fr(0)]*unknowns; sol[fc]=Fr(1)
        for i,c in enumerate(piv): sol[c]=-A[i][fc]
        sols.append(sol)
    # evaluation f -> f(e_{11}) = T*e_0col ; entries (irow,0) = unknown (irow*n+0)*n+0
    Mtx=[[sol[(irow*n+0)*n+0] for irow in range(rp)] for sol in sols]
    B=[row[:] for row in Mtx]; rk=0; rrr=0
    for c in range(rp):
        pr=None
        for rr in range(rrr,len(B)):
            if B[rr][c]!=0: pr=rr; break
        if pr is None: continue
        B[rrr],B[pr]=B[pr],B[rrr]; pv=B[rrr][c]; B[rrr]=[x/pv for x in B[rrr]]
        for rr in range(len(B)):
            if rr!=rrr and B[rr][c]!=0:
                fct=B[rr][c]; B[rr]=[B[rr][cc]-fct*B[rrr][cc] for cc in range(rp)]
        rrr+=1; rk+=1
    ok['eval_iso_ok']=(rk==rp)
    # f(e)=0 => f=0
    ok['f_e_determines_ok']=all(any(sol[(irow*n+0)*n+0]!=0 for irow in range(rp)) for sol in sols)
    # also check each solution really is S-linear (independent verification)
    good=True
    for sol in sols:
        T=[[sol[i*n+t] for t in range(n)] for i in range(dimP)]
        for _ in range(5):
            w=[Fr(rnd.randint(-3,3)) for _ in range(n)]
            g=randmat()
            wg=[sum(w[j]*g[j][k] for j in range(n)) for k in range(n)]
            lhs=[sum(T[i][t]*wg[t] for t in range(n)) for i in range(dimP)]
            fw=[sum(T[i][t]*w[t] for t in range(n)) for i in range(dimP)]
            rhs=[]
            for irow in range(rp):
                for k in range(n):
                    rhs.append(sum(fw[irow*n+l]*g[l][k] for l in range(n)))
            if lhs!=rhs: good=False
    ok['solutions_are_Slinear']=good
    return ok

res={}
for n in (1,2,3):
    for r in (1,2):
        for rp in (1,2):
            res[f"n{n}_r{r}_rp{rp}"]=check(n,r,rp,seed=12345)
keys=['module_axioms','balanced','S_linear','inverse','consistent','Hom_dim_ok','eval_iso_ok','f_e_determines_ok','solutions_are_Slinear']
allgood=all(all(v[k] for k in keys) for v in res.values())
print("RESULT: "+json.dumps({"all_ok":allgood,"cases":len(res),
  "failures":{k:{kk:vv for kk,vv in v.items() if kk in keys and not vv} for k,v in res.items() if not all(v[kk] for kk in keys)}}, sort_keys=True))