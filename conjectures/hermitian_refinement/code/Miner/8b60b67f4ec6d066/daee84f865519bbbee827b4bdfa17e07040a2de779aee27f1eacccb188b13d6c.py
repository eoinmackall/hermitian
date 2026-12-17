import json, itertools as it
from sympy import Matrix, Symbol, expand, rem
out={}
a=Symbol('a'); Phi=Matrix([[0,-a],[a,0]]); out['det_Phi']=str(Phi.det())
t=Symbol('t')
for c0,c1 in it.product([0,1,2,-1],[0,1,2]):
    av=c0+c1*t; d=rem(expand(av*av),t**2,t)
    assert (d.subs(t,0)!=0)==(c0!=0)                     # adjoint iso (det=a^2) iff a unit
out['dual_numbers']='checked: det(phi_a)=a^2, unit iff a unit in Q[t]/(t^2)'
for p in (3,5):
    elts=list(it.product(range(p),repeat=2))
    for av in range(p):
        om=lambda v,w,av=av:(av*(v[0]*w[1]-v[1]*w[0]))%p
        assert all(om(v,v)==0 for v in elts)
        assert all(om(v,w)==(-om(w,v))%p for v in elts for w in elts)
        imgs=[tuple(om(u,w) for w in elts) for u in elts]
        bijective=len(set(imgs))==len(imgs)
        assert bijective==(av!=0)                        # adjoint iso  <=>  Lambda^2 map iso
    out['prime_'+str(p)]='adjoint iso iff av!=0, both directions checked on all forms'
print("RESULT: "+json.dumps(out,sort_keys=True))
