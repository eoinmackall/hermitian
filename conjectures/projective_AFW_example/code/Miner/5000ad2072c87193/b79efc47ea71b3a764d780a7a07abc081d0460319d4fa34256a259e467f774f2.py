import itertools, json

# Free graded-commutative model in even degrees (so commutative):
# degree-2 generators b,t,c,w ; degree-4 generator e.  Truncate above degree 6.
def mul(m1, m2):                      # monomial = (e-count, sorted tuple of degree-2 letters)
    e = m1[0]+m2[0]
    if e > 1: return None             # e*e has degree 8 > 6  -> 0
    f = tuple(sorted(m1[1]+m2[1]))
    if 4*e + 2*len(f) > 6: return None
    return (e, f)

def pmul(p, q):
    out = {}
    for m1,a in p.items():
        for m2,b_ in q.items():
            m = mul(m1,m2)
            if m is None: continue
            out[m] = out.get(m,0)+a*b_
    return {m:v for m,v in out.items() if v}

def padd(p,q):
    out = dict(p)
    for m,v in q.items(): out[m] = out.get(m,0)+v
    return {m:v for m,v in out.items() if v}

def psub(p,q): return padd(p, {m:-v for m,v in q.items()})
def const(n): return {} if n==0 else {(0,()):n}
def gen(x): return {(1,()) if x=='e' else (0,(x,)):1}
def scale(p,n): return {m:v*n for m,v in p.items() if v}

b,t,c,w,e = gen('b'),gen('t'),gen('c'),gen('w'),gen('e')
ell = padd(b, scale(t,2))                       # ell = b + 2t  (same mod-2 reduction as b)

ell2 = pmul(ell,ell)
ellc = pmul(ell,c)
d    = padd(scale(e,2), scale(padd(ell2,ellc),-1))   # from l^2 + l.c + d = 2e  (lemma 907fd5)

assert psub(padd(padd(ell2,ellc), d), scale(e,2)) == {}      # relation holds identically

b2   = pmul(b,b)
hyp1 = pmul(b2,w)                                 # int (b^2 + 0).w       : odd   (hypothesis, d=0)
hyp2 = pmul(padd(b2,d), w)                        # int (b^2 + d).w       : odd   (hypothesis, d=d)
conc = pmul(pmul(b,c),w)                          # int b.c_1(M).w        : want odd

def integral(p, vals): return sum(a*vals[m] for m,a in p.items())

S = sorted(set(list(hyp1)+list(hyp2)+list(conc)))
bad = []
for bits in itertools.product([0,1], repeat=len(S)):
    vals = {m:bit for m,bit in zip(S,bits)}
    if integral(hyp1,vals)%2==1 and integral(hyp2,vals)%2==1 and integral(conc,vals)%2!=1:
        bad.append(vals)
assert not bad, bad[:2]

# independent route: int(l^2+l.c+d).w even, int d.w even, int b^2 w odd  =>  int b.c.w odd
P2 = padd(padd(ell2,ellc), d)
dw = pmul(d,w)
S2 = sorted(set(list(P2)+list(dw)+list(hyp1)+list(conc)))
bad2 = []
for bits in itertools.product([0,1], repeat=len(S2)):
    vals = {m:bit for m,bit in zip(S2,bits)}
    if integral(P2,vals)%2==0 and integral(dw,vals)%2==0 and integral(hyp1,vals)%2==1 \
       and integral(conc,vals)%2!=1:
        bad2.append(vals)
assert not bad2, bad2[:2]

# algebraic identities behind lemma 907fd5's conclusion, from a rank-4 v:
ch1 = padd(c, scale(ell,2))                                   # c := ch_1(v) - 2 ell
q   = padd(padd(pmul(ch1,ch1), scale(pmul(ch1,ell),-1)), ell2)   # ch1^2 - ch1.ell + ell^2
q_expected = padd(padd(pmul(c,c), scale(ellc,3)), scale(ell2,3)) # c^2 + 3 c.ell + 3 ell^2
assert psub(q, q_expected) == {}
d_hodge = padd(q, pmul(c,c))                                  # (2,2) integral class
lhs  = padd(padd(ell2,ellc), d_hodge)
rhs  = padd(padd(scale(ell2,4), scale(ellc,4)), scale(pmul(c,c),2))  # = 2(2l^2+2lc+c^2)
assert psub(lhs, rhs) == {}

def show(m): return "*".join((["e"] if m[0] else [])+list(m[1]))
out = {"seed": "none: exhaustive over all 2^|S| assignments, no randomness", "parity_check_route1_ok": not bad, "parity_check_route2_ok": not bad2,
       "identities_ok": True, "monomials_used": [show(m) for m in S],
       "n_monomials_route2": len(S2)}
print("RESULT: " + json.dumps(out, sort_keys=True))
