import sympy as sp, json

a,b,c,d,p,q,s,nu = sp.symbols('a b c d p q s nu')
Phi = sp.Matrix([[a,b],[c,d]])          # phi_ij
Bi  = sp.Matrix([[p,q],[q,s]])          # symmetric b_i
eps = sp.Symbol('eps')                  # c_ij = +-1, scalar
lam = nu**2                             # lambda_ij = n_ij^2
Sig = (eps/nu)*Phi                      # sigma_ij = n_ij^{-1} c_ij phi_ij
bj  = sp.expand(Phi.T*Bi*Phi)           # hypothesis: b_j = t phi_ij b_i phi_ij

correct_matrix_ok = all(sp.simplify(((lam*(Sig.T*Bi*Sig)).subs(eps,e))[i,j] - bj[i,j]) == 0
                        for e in (1,-1) for i in range(2) for j in range(2))
wrong_matrix_ok = all(sp.simplify(((lam*(Sig*Bi.T*Sig)).subs(eps,e))[i,j] - bj[i,j]) == 0
                      for e in (1,-1) for i in range(2) for j in range(2))
WR = lam*(Sig*Bi.T*Sig) - bj
wrong_resid = sp.Matrix([[sp.simplify(WR[i,j].subs(eps,1)) for j in range(2)] for i in range(2)])

Ph = sp.Matrix([[-2,-2],[-1,-2]]); Bid = sp.eye(2)
bjd = sp.expand(Ph.T*Bid*Ph); wrongd = sp.expand(Ph*Bid*Ph)

sym_ok = sp.simplify((Phi.T*Bi*Phi) - (Phi.T*Bi*Phi).T) == sp.zeros(2,2)
det_ok = sp.simplify(sp.factor(sp.det(Phi.T*Bi*Phi) - sp.det(Phi)**2*sp.det(Bi))) == 0

Sinv = Sig.inv()
E1 = lam*(Sig.T*Bi) - bj*Sinv   # correct identity:  lambda * t sigma b_i = b_j sigma^{-1}
id1 = sp.Matrix([[sp.simplify(E1[i,j].subs(eps,1)) for j in range(2)] for i in range(2)]) == sp.zeros(2,2)
E2 = Bi.inv()*Sig.T.inv() - lam*Sig*bj.inv()   # correct: b_i^{-1} (t sigma)^{-1} = lambda sigma b_j^{-1}
id2 = sp.Matrix([[sp.simplify(E2[i,j].subs(eps,1)) for j in range(2)] for i in range(2)]) == sp.zeros(2,2)

x1,x2,y1,y2,t11,t12,t21,t22 = sp.symbols('x1 x2 y1 y2 t11 t12 t21 t22')
X = sp.Matrix([x1,x2]); Y = sp.Matrix([y1,y2]); T = sp.Matrix([[t11,t12],[t21,t22]])
B = sp.Matrix([[p,q],[q,s]])
adj = B.inv()*T.T*B
adj_ok = sp.simplify(((T*X).T*B*Y)[0] - (X.T*B*adj*Y)[0]) == 0
tau2_ok = sp.simplify(B.inv()*adj.T*B - T) == sp.zeros(2,2)

res = {
 "correct_criterion_lambda_tsigma_bi_sigma_eq_bj_holds": bool(correct_matrix_ok),
 "wrong_criterion_lambda_sigma_transbi_sigma_holds": bool(wrong_matrix_ok),
 "wrong_criterion_residual": [[str(z) for z in row] for row in wrong_resid.tolist()],
 "concrete_bj_tphiIphi": [[str(z) for z in row] for row in bjd.tolist()],
 "concrete_phi_transI_phi": [[str(z) for z in row] for row in wrongd.tolist()],
 "concrete_bj_symmetric": bool(bjd == bjd.T), "concrete_bj_det": int(bjd.det()),
 "concrete_wrong_symmetric": bool(wrongd == wrongd.T),
 "b_j_always_symmetric": bool(sym_ok), "det_identity": bool(det_ok),
 "identity_trans_sigma_bi_eq_bj_sigma_inv": bool(id1),
 "identity_biinv_transsigma_inv_eq_sigma_bjinv": bool(id2),
 "adjoint_formula_ok": bool(adj_ok), "tau_squared_ok": bool(tau2_ok),
}
assert res["correct_criterion_lambda_tsigma_bi_sigma_eq_bj_holds"]
assert res["b_j_always_symmetric"] and res["det_identity"]
assert res["identity_trans_sigma_bi_eq_bj_sigma_inv"] and res["identity_biinv_transsigma_inv_eq_sigma_bjinv"]
assert res["adjoint_formula_ok"] and res["tau_squared_ok"]
assert not res["wrong_criterion_lambda_sigma_transbi_sigma_holds"]
assert res["concrete_bj_tphiIphi"] != res["concrete_phi_transI_phi"]
print("RESULT: " + json.dumps(res, sort_keys=True))
