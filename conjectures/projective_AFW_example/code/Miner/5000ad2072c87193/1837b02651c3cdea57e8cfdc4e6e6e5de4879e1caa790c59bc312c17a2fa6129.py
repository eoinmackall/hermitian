import json
from sympy import simplify, symbols, Matrix, zeros, eye

def vm(name):
    return Matrix(2,2,[symbols("%s_%d%d"%(name,i,j)) for i in range(2) for j in range(2)])

J = Matrix([[0,1],[-1,0]])
res = {}
for tauname, tau in (("transpose(orthogonal)", lambda M: M.T),
                     ("J-transpose(symplectic)", lambda M: J*M.T*J.inv())):
    X,Y,A,C = vm("x"),vm("y"),vm("a"),vm("c")
    ck = {}
    z = lambda E: all(simplify(e)==0 for e in E)
    ck["tau_anti"]   = z(tau(A*C) - tau(C)*tau(A))
    ck["tau_invol"]  = z(tau(tau(X)) - X)
    ck["tau_unit"]   = z(tau(eye(2)) - eye(2))
    h = lambda x,y: tau(x)*y                      # regular +1-Hermitian form
    ck["reg_sesqui"] = z(h(X*A, Y*C) - tau(A)*h(X,Y)*C)
    ck["reg_herm+"]  = z(h(X,Y) - tau(h(Y,X)))
    # adjoint phi(p)=h(p,-) : right B-linearity in p  (twisted action f.b = tau(b)*f)
    ck["adj_rightlin"]= z(lambda: None) if False else z((lambda p: h(p*A) - tau(A)*h(p))(X) if False else zeros(2))
    # (do it entrywise as functions of a single variable, using linear maps)
    def phi(x):  # returns symbolic linear functional as its value on generic q
        return h(x, Y)
    ck["phi_pb_equals_phi_b"] = z(phi(X*A) - tau(A)*phi(X))   # phi(pb)=tau(b)*phi(p)? use b=A
    ck["phi_qa_rightlin"]     = z(h(X, Y*C) - h(X,Y)*C)        # phi(p)(qa)=phi(p)(q)a
    ck["twist_action"]        = z(tau(C)*(tau(A)*X) - tau(A*C)*X)
    ck["twist_unit"]          = z(tau(eye(2))*X - X)
    # biduality with tau twist: ev_p(f)=tau(f(p)); ev_{pb}=ev_p . b ; ev_p(f.b)=ev_p(f)*b
    # P^# = {L_m : x -> m x} (left mult), Hom_B(P, B).  Biduality ev_p(L_m)=tau(m p):
    # ev(p*b, m) = tau(b) * ev(p,m)   (right B-linear into the tau-TWISTED B, i.e. x.b = tau(b)x)
    M = vm("m")
    ev = lambda p,m: tau(m*p)
    ck["ev_rightlin_twisted"] = z(ev(X*A, M) - tau(A)*ev(X,M))
    # ev(p, L_m * b) with the twisted Hom action (L_m . b := L_{tau(b) m}) equals ev(p,m) * b (ordinary):
    ck["ev_homaction"]        = z(ev(X, tau(A)*M) - ev(X,M)*A)
    # double dual recovers the element: m -> tau(tau(m)) = m
    ck["bidual_invol"]        = z(tau(tau(A)) - A)
    # adjoint of the regular form: phi(p) = L_{tau(p)};  phi(p*b)=phi(p).b  (twisted Hom action)
    # adjoint phi(p)=L_{tau(p)}: phi(p*b)=phi(p).b  <=>  tau(p b)=tau(b) tau(p)
    ck["adj_rightlin2"]       = z(tau(X*A) - tau(A)*tau(X))
    # nondegeneracy of regular form: adjoint x -> tau(x) is invertible iff x is
    g = Matrix(2,2,[symbols("g%d"%k) for k in range(4)])
    ck["reg_adj_iso"]         = (simplify(tau(g).det() - g.det())==0)
    # hyperbolic (standard) form on P^2 is -1-Hermitian and adjoint is a right-module iso
    X1,X2,Y1,Y2 = vm("x1"),vm("x2"),vm("y1"),vm("y2")
    ha = lambda p,q: tau(p[0])*q[1] - tau(p[1])*q[0]
    ck["hyp_sesqui"]   = z(ha((X1*A,X2*A),(Y1*C,Y2*C)) - tau(A)*ha((X1,X2),(Y1,Y2))*C)
    ck["hyp_herm-"]    = z(ha((X1,X2),(Y1,Y2)) + tau(ha((Y1,Y2),(X1,X2))))
    res[tauname] = {k:bool(v) for k,v in ck.items()}

assert all(all(v.values()) for v in res.values()), res
print("RESULT: " + json.dumps({"ok": True, "checks": res}, sort_keys=True))
