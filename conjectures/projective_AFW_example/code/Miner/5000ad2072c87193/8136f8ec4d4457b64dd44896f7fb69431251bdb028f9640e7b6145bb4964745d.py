import sympy as sp
import json

# Verify the two formal identities behind the twist-by-a-square-root argument.
# Work in a commutative Q-algebra with generators ch_0..ch_6 (Chern character components of v,
# of "weight" i, i.e. cohomological degree 2i) and m, l1 (= c1(M), c1(L1)), all even/commuting.
N = 6
ch = [sp.Symbol('ch%d' % i) for i in range(N+1)]
m, l1 = sp.Symbol('m'), sp.Symbol('l1')
l2 = l1 + 2*m   # l2 - l1 = 2m

def series(expr_weights):
    """expr_weights: list of (coefficient-expression, weight) -> truncated total series symbol;
       we simply build a polynomial in a dummy bookkeeping symbol t tracking weight."""
    pass

t = sp.Symbol('t')

def mult_by_linebundle(cs, x):
    """Chern character of [Line bundle with c1=x] * v, given ch(v) components list cs (index=weight)."""
    out = []
    for i in range(N+1):
        s = sp.Rational(0)
        for j in range(i+1):
            s += cs[j] * x**(i-j) / sp.factorial(i-j)
        out.append(sp.expand(s))
    return out

def dual(cs):
    return [sp.expand((-1)**i * c) for i, c in enumerate(cs)]

def D(cs, x):
    """D_x(v) = [L] v^vee with c1(L)=x."""
    return mult_by_linebundle(dual(cs), x)

cs = ch[:]

# Identity (A):  Hodge-twist invariance:  exp(-l2/2)*ch([M]v) == exp(-l1/2)*ch(v)  coefficientwise.
lhsA = mult_by_linebundle(cs, m)          # ch([M] v)
def twist(cs, x):                          # e^{x} * cs  coefficientwise
    return mult_by_linebundle(cs, x)
A_lhs = twist(lhsA, -sp.Rational(1,2)*l2)
A_rhs = twist(cs, -sp.Rational(1,2)*l1)
okA = all(sp.expand(a-b) == 0 for a,b in zip(A_lhs, A_rhs))

# Identity (B):  D_{l2}([M] v) == [M] * D_{l1}(v)   coefficientwise up to weight N.
B_lhs = D(mult_by_linebundle(cs, m), l2)
B_rhs = mult_by_linebundle(D(cs, l1), m)
okB = all(sp.expand(a-b) == 0 for a,b in zip(B_lhs, B_rhs))

# Identity (C): rank preservation: weight-0 component of [M]v equals that of v (rank is ch_0).
okC = sp.expand(mult_by_linebundle(cs, m)[0] - cs[0]) == 0

# Identity (D): the inverse of "multiply by [M]" is "multiply by [M^vee]" (c1 = -m) on ch-level.
okD = all(sp.expand(a-b)==0 for a,b in zip(mult_by_linebundle(mult_by_linebundle(cs,-m), m), cs))

res = {"identityA_Hodge_twist": bool(okA), "identityB_involution": bool(okB),
       "identityC_rank": bool(okC), "identityD_inverse": bool(okD), "N": N}
assert okA and okB and okC and okD
print("RESULT: " + json.dumps(res))
