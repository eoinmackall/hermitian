import sympy as sp, json
x, l, t, c2g = sp.symbols('x ell t c2')

def parts_of(expr_t, kmax=3):
    """homogeneous parts by t-degree (t = Chern-root bookkeeping; t^k = cohomological degree 2k)"""
    e = sp.expand(sp.series(sp.simplify(expr_t), t, 0, kmax+1).removeO())
    return [sp.simplify(e.coeff(t,k)) for k in range(kmax+1)]

# ---------- (1) the hyperbolic rank-2 bundle E = M (+) (M^vee otimes L), c1(M)=x, c1(L)=ell ----------
# splitting principle: Chern roots x and ell-x;  ch(E)=e^{x}+e^{ell-x};  e^{-ell/2}ch(E)=e^{y}+e^{-y}=2cosh(y), y=x-ell/2
CH   = sp.exp(t*x) + sp.exp(t*l - t*x)          # t-homogeneous ch
CC   = sp.exp(-t*l/2)*CH
cC   = parts_of(CC)
cosh = parts_of(2*sp.cosh(t*(x - l/2)))
print("e^{-ell/2}ch(E), degree-2k parts k=0..3:", [str(c) for c in cC])
assert cC == cosh                                   # exact identity in degrees <= 6

c2E = sp.expand(x*(l-x))                            # c2(E)= x(ell-x)
assert cC[0] == 2 and cC[1] == 0 and cC[3] == 0     # rank 2, deg-2 comp 0, deg-6 comp 0
assert sp.simplify(cC[2] - (l**2/4 - c2E)) == 0     # deg-4 comp = ell^2/4 - c2(E)
assert sp.simplify(cC[2] - sp.expand((x-l/2)**2)) == 0   # = (x - ell/2)^2

# cross-check deg-2 and deg-4 parts against the universal Chern-class expressions (rank 2: c_i=0 for i>2)
ch_by_c = {0: 2, 1: t*l, 2: t**2*(l**2/2 - c2E), 3: t**3*(l**3/6 - l*c2E/2)}   # ch_3=(c1^3-3c1c2)/6 for rank 2
parts_via_c = parts_of(sp.exp(-t*l/2)*sum(ch_by_c[k] for k in ch_by_c))
print("via Chern classes:", [str(p) for p in parts_via_c])
assert parts_via_c == cC

# ---------- (2) general rank-2 bundle with c1=ell : odd parts of e^{-ell/2}ch vanish (deg<=6) ----------
a = sp.symbols('a')     # generic c2; Chern roots x1,x2 with x1+x2=ell ; c2=a
x1, x2 = sp.symbols('x1 x2')
gen = sp.exp(t*x1) + sp.exp(t*x2)
sub = {x2: l - x1}
g = parts_of((sp.exp(-t*l/2)*gen).subs(sub))
print("generic rank-2 (c1=ell): parts k=0..3 =", [str(sp.simplify(p)) for p in g])
assert sp.simplify(g[1]) == 0 and sp.simplify(g[3].expand()) == 0     # deg2 and deg6 parts vanish identically
assert sp.simplify(g[2] - (l**2/2 - (x1*(l-x1)))) == sp.simplify(0) or \
       sp.simplify(g[2].subs(x1, x) - (l**2/4 - sp.expand(x*(l-x)))) == 0   # deg4 = ell^2/4 - c2

RESULT = {"E_parts_k0..3": [str(c) for c in cC],
          "identity_e^{-l/2}ch(E)=2cosh(x-l/2) up to degree 6": True,
          "deg4_component_equals_(x-l/2)^2_equals_l^2/4-c2(E)": True,
          "deg6_component_of_any_rank2_with_c1=ell": "0 (identically, in degrees<=6)",
          "c2(E)": str(c2E)}
print("RESULT: " + json.dumps(RESULT, sort_keys=True))