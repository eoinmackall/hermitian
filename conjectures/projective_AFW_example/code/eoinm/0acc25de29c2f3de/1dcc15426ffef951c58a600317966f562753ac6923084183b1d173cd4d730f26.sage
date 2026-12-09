
import json
K = CyclotomicField(8); z = K.gen(); i = z**2
assert z**4 == -1 and i**2 == -1 and i != 1 and i != -1
PR = PolynomialRing(K, names=('s','t','x0','x1','x2','x3'))
s,t,x0,x1,x2,x3 = PR.gens()
F = x0**4+x1**4+x2**4+x3**4
def Fsub(v): return F(x0=v[0], x1=v[1], x2=v[2], x3=v[3])
# C = {x0 = z x1, x2 = z x3}, C' = {x0 = -z x1, x2 = z x3}
Cparam  = (z*s, s, z*t, t)
Cp_param = (-z*s, s, z*t, t)
assert Fsub(Cparam) == 0 and Fsub(Cp_param) == 0
g = lambda v: (i*v[0], -i*v[1], v[2], v[3])
img = g(Cparam)
assert PR(img[0]+z*img[1]) == 0 and PR(img[2]-z*img[3]) == 0   # g(C) subset C'
imgp = g(Cp_param)
assert PR(imgp[0]-z*imgp[1]) == 0 and PR(imgp[2]-z*imgp[3]) == 0
# g has order 4 in PGL_4
gm = lambda k: Matrix(K, [[i**k,0,0,0],[0,(-i)**k,0,0],[0,0,1,0],[0,0,0,1]])
assert gm(4) == identity_matrix(K,4)
assert all(gm(2) != lam*identity_matrix(K,4) for lam in [K(1),K(-1),i,-i])
assert all(gm(k) != lam*identity_matrix(K,4) for k in [1,3] for lam in [K(1),K(-1),i,-i])
# C cap C' : unique point, transverse
M = Matrix(K, [[1,-z,0,0],[0,0,1,-z],[1,z,0,0],[0,0,1,-z]])
assert M.rank() == 3 and M.right_kernel().dimension() == 1
assert (M*vector(K,[0,0,z,1])).is_zero()
assert Matrix(K, [[z,1,0,0],[-z,1,0,0]]).rank() == 2
# lattice arithmetic, basis (H, C, C')
G = Matrix(ZZ, [[4,1,1],[1,-2,1],[1,1,-2]])
def dot(a,b):
    w = G*vector(ZZ,b); return sum(a[k]*w[k] for k in range(3))
Hv=[1,0,0]; Cv=[0,1,0]; Cpv=[0,0,1]
D=[Cv[k]+Cpv[k] for k in range(3)]; u=[2*D[k]-Hv[k] for k in range(3)]
vals = {"H2":dot(Hv,Hv),"C2":dot(Cv,Cv),"Cp2":dot(Cpv,Cpv),"C.Cp":dot(Cv,Cpv),
        "D2":dot(D,D),"H.D":dot(Hv,D),"H.u":dot(Hv,u),"D.u":dot(D,u),"D.u_mod4":dot(D,u)%4}
assert vals["H2"]==4 and vals["C2"]==-2 and vals["Cp2"]==-2 and vals["C.Cp"]==1
assert vals["D2"]==-2 and vals["H.D"]==2 and vals["H.u"]==0
assert vals["D.u"]==-6 and vals["D.u_mod4"]==2
# independent cross-check: all 48 lines of the Fermat quartic and their incidence graph
roots = [z,-z,z**3,-z**3]
assert all(r**4 == -1 for r in roots) and len(set(roots)) == 4
lines=[]
for (p,q) in [((0,1),(2,3)),((0,2),(1,3)),((0,3),(1,2))]:
    for al in roots:
        for be in roots:
            lines.append((p,q,al,be))
assert len(lines)==48
vecs=[]
for (p,q,al,be) in lines:
    (k,l),(m,n)=p,q
    v1=[K(0)]*4; v1[k]=al; v1[l]=K(1)
    v2=[K(0)]*4; v2[m]=be; v2[n]=K(1)
    xs=[PR(0)]*4; xs[l]=s; xs[n]=t; xs[k]=al*s; xs[m]=be*t
    assert Fsub(xs)==0
    vecs.append((vector(K,v1),vector(K,v2)))
N=48
def ent(a,b):
    if a==b: return -2
    r = Matrix(K,[vecs[a][0],vecs[a][1],vecs[b][0],vecs[b][1]]).rank()
    assert r in (3,4)
    return 1 if r==3 else 0
Gram = Matrix(ZZ, N, N, ent)
assert Gram.is_symmetric()
idxC  = lines.index(((0,1),(2,3),z,z))
idxCp = lines.index(((0,1),(2,3),-z,z))
assert Gram[idxC][idxCp]==1 and Gram[idxC][idxC]==-2 and Gram[idxCp][idxCp]==-2
vals["D2_from_48_lines"] = int(Gram[idxC][idxC]+2*Gram[idxC][idxCp]+Gram[idxCp][idxCp])
assert vals["D2_from_48_lines"] == -2
vals["gram_rank"]=int(Gram.rank())
vals["gram_is_even_up_to_diag"] = all((2*Gram[a][b])%2==0 for a in range(N) for b in range(N))
print("RESULT: " + json.dumps({k:int(v) for k,v in vals.items()}, sort_keys=True))
