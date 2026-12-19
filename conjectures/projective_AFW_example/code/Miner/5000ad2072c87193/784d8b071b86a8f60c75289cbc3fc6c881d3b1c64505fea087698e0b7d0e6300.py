"""
Exact symbolic verification of the two identities the verifier flagged.

MODEL.  A differential form is a dict {sorted tuple of basis 1-form labels: sympy
coefficient}, i.e. an element of the exterior algebra over C on labelled 1-forms;
wedge is the graded antisymmetric product (a blade with a repeated label is 0; the
sign is the parity of the concatenated sequence).  All arithmetic exact (sympy).

CHECKS for FIX 1  (the positivity (dagger): int_X sigma ^ sigma_bar > 0):
  A  (i/2) dz_j ^ dbar_j = dx_j ^ dy_j  (j=1,2), hence omega_h = (i/2)sum dz_j^dbar_j = sum dx_j^dy_j
  B  omega_h ^ omega_h = 2 VOL, i.e. omega_h^2/2 = VOL = dV_h (complex orientation)
  C  dz1^dz2^db1^db2 = 4 VOL = 2 omega_h^2   (coefficient exactly 4)
  D  sigma = f dz1^dz2  =>  sigma ^ sigma_bar = 4 |f|^2 dV_h
  E  sigma_bar ^ sigma = sigma ^ sigma_bar (2-forms commute), so int sigma^sigbar is real
  F  sigma ^ sigma = 0 (no (4,0)-forms on a surface: only two holomorphic 1-forms)
  H  Hodge-Riemann alternative form: sigma = alpha + i beta (alpha,beta real generic 2-forms):
     coeff of VOL in sigma^sigbar = int alpha^2 + int beta^2 (real, = its own conjugate);
     coeff in sigma^sigma = (int alpha^2 - int beta^2) + 2i int alpha beta;
     sigma^sigma = 0 => int alpha^2 = int beta^2, int alpha beta = 0 => int sigma sigbar = 2 int alpha^2.

CHECKS for FIX 2 (horizontality, computed not quoted), in the (p,q)-model on z1,z2,b1,b2:
  G  sigma^(1,1)=0 and sigma^sigma=0 while sigma^sigma_bar != 0; and for
     sdot = a*sigma + b*sigma_bar + eta (eta of type (1,1)):  sdot^sigma = b*(sigma_bar^sigma)
     exactly (the a*sigma term drops because sigma^sigma=0), so differentiating
     int sigma_t^sigma_t = 0 forces b = 0 since int sigma_bar^sigma != 0.
"""
import json
from sympy import I, simplify, expand, symbols, Rational

def zero():
    return {}

def smul(c, a):
    c = expand(c)
    if c == 0:
        return {}
    return {k: expand(v * c) for k, v in a.items()}

def add(*fs):
    r = {}
    for f in fs:
        for k, v in f.items():
            r[k] = r.get(k, 0) + v
            if simplify(r[k]) == 0:
                del r[k]
    return r

def blade(labels):
    s = list(labels)
    if len(set(s)) != len(s):
        return {}
    sign = 1
    for i in range(len(s)):
        for j in range(i + 1, len(s)):
            if s[i] > s[j]:
                sign = -sign
    return {tuple(sorted(s)): sign}

def wedge(a, b):
    r = {}
    for A, ca in a.items():
        for B, cb in b.items():
            s = list(A) + list(B)
            if len(set(s)) != len(s):
                continue
            sign = 1
            for i in range(len(s)):
                for j in range(i + 1, len(s)):
                    if s[i] > s[j]:
                        sign = -sign
            k = tuple(sorted(s))
            r[k] = r.get(k, 0) + sign * ca * cb
            if simplify(r[k]) == 0:
                del r[k]
    return r

def eq(a, b):
    return all(simplify(v) == 0 for v in add(a, smul(-1, b)).values())

def coeff_of(f, key):
    return simplify(f.get(key, 0))

# --------------------------- real model -------------------------------------
dx1, dy1, dx2, dy2 = blade(['x1']), blade(['y1']), blade(['x2']), blade(['y2'])
dz1 = add(dx1, smul(I, dy1))
db1 = add(dx1, smul(-I, dy1))
dz2 = add(dx2, smul(I, dy2))
db2 = add(dx2, smul(-I, dy2))
VOL = blade(['x1', 'y1', 'x2', 'y2'])
VOLKEY = ('x1', 'x2', 'y1', 'y2')

# (A)
okA = eq(smul(Rational(1, 2) * I, wedge(dz1, db1)), wedge(dx1, dy1)) and \
      eq(smul(Rational(1, 2) * I, wedge(dz2, db2)), wedge(dx2, dy2))
assert okA
omega = add(wedge(dx1, dy1), wedge(dx2, dy2))
assert eq(smul(Rational(1, 2) * I, add(wedge(dz1, db1), wedge(dz2, db2))), omega)

# (B)
okB = eq(wedge(omega, omega), smul(2, VOL))
assert okB

# (C)
lhs_C = wedge(wedge(dz1, dz2), wedge(db1, db2))
okC = eq(lhs_C, smul(4, VOL)) and eq(lhs_C, smul(2, wedge(omega, omega)))
assert okC
# VOL itself is stored under the sorted key with its own sign, so compare
# coefficients RELATIVE to those of VOL: the ratio must be exactly 4.
ratio_C = simplify(coeff_of(lhs_C, VOLKEY) / coeff_of(VOL, VOLKEY))
assert ratio_C == 4, (coeff_of(lhs_C, VOLKEY), coeff_of(VOL, VOLKEY), ratio_C)
assert VOLKEY in VOL and len(VOL) == 1
ratio_C2 = simplify(coeff_of(lhs_C, VOLKEY) / coeff_of(smul(2, wedge(omega, omega)), VOLKEY))
assert ratio_C2 == 1, ratio_C2

# (D)
F, Fb = symbols('F Fbar', commutative=True)
sigma_r = smul(F, wedge(dz1, dz2))
sigmab_r = smul(Fb, wedge(db1, db2))
lhs_D = wedge(sigma_r, sigmab_r)
okD = eq(lhs_D, smul(4 * F * Fb, VOL))
assert okD
fnum = 2 + 3 * I
okDpos = simplify(fnum * fnum.conjugate()) == 13

# (E)
okE = eq(wedge(sigmab_r, sigma_r), lhs_D)
assert okE

# (F) in the (p,q) model
Z1, Z2, B1, B2 = blade(['z1']), blade(['z2']), blade(['b1']), blade(['b2'])
sig_c = wedge(Z1, Z2)
sigb_c = wedge(B1, B2)
H11_basis = [wedge(z, b) for z in (Z1, Z2) for b in (B1, B2)]
okF = (wedge(sig_c, sig_c) == {}) and all(wedge(sig_c, eta) == {} for eta in H11_basis) \
      and wedge(sig_c, sigb_c) != {}
assert okF

# (H) Hodge-Riemann alternative
symsA = symbols('a01 a02 a03 a12 a13 a23', real=True, commutative=True)
symsB = symbols('b01 b02 b03 b12 b13 b23', real=True, commutative=True)
pairs = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]
rb = ['x1', 'y1', 'x2', 'y2']
alpha, beta = {}, {}
for (p, q), A, B in zip(pairs, symsA, symsB):
    alpha = add(alpha, smul(A, blade([rb[p], rb[q]])))
    beta = add(beta, smul(B, blade([rb[p], rb[q]])))
intAA = coeff_of(wedge(alpha, alpha), VOLKEY)
intBB = coeff_of(wedge(beta, beta), VOLKEY)
intAB = coeff_of(wedge(alpha, beta), VOLKEY)
sig_h = add(alpha, smul(I, beta))
sigb_h = add(alpha, smul(-I, beta))
Sss = coeff_of(wedge(sig_h, sig_h), VOLKEY)
Ssb = coeff_of(wedge(sig_h, sigb_h), VOLKEY)
okH1 = simplify(Sss - (intAA - intBB + 2 * I * intAB)) == 0
okH2 = simplify(Ssb - (intAA + intBB)) == 0
okH3 = simplify(Ssb - Ssb.conjugate()) == 0                    # int sigma^sigbar real
okH4 = simplify(Sss - Sss.conjugate() - 4 * I * intAB) == 0    # conj(int sigma^sigma)=int sigbar^sigbar
okH5 = simplify((Ssb - 2 * intAA).subs({intAB: 0}).subs({intBB: intAA})) == 0
assert okH1 and okH2 and okH3 and okH4 and okH5

# (G) FIX 2
a, b = symbols('a b', commutative=True)
cc = symbols('c11 c12 c21 c22', commutative=True)
eta = {}
for t, e in zip(cc, H11_basis):
    eta = add(eta, smul(t, e))
sdot = add(smul(a, sig_c), smul(b, sigb_c), eta)
okG1 = eq(wedge(sdot, sig_c), smul(b, wedge(sigb_c, sig_c)))
okG2 = coeff_of(wedge(sigb_c, sig_c), ('b1', 'b2', 'z1', 'z2')) != 0 and wedge(sigb_c, sig_c) != {}
okG3 = wedge(smul(a, sig_c), sig_c) == {}          # a-term invisible: the point of the fix
assert okG1 and okG2 and okG3

out = {
    "A_(i/2)dz^dbar=dx^dy": bool(okA),
    "B_omega^2=2VOL": bool(okB),
    "C_ratio_to_4VOL": int(ratio_C),
    "C_ratio_to_2omega_sq": int(ratio_C2),
    "C_equals_2_omega_sq": bool(eq(lhs_C, smul(2, wedge(omega, omega)))),
    "D_sigma^sigbar=4|f|^2 dV": bool(okD),
    "D_|f|^2_positive_example": bool(okDpos),
    "E_int_sigma_sigbar_symmetric": bool(okE),
    "F_sigma^sigma=0_and_sigma^(1,1)=0_and_sigma^sigbar_ne_0": bool(okF),
    "G_sdot^sigma=b*(sigbar^sigma)": bool(okG1),
    "G_sigbar^sigma_nonzero": bool(okG2),
    "G_a_sigma_term_invisible": bool(okG3),
    "H_sigmasigbar=inta2+intb2": bool(okH2),
    "H_sigmasigbar_real": bool(okH3),
    "H_sigmasigma=inta2-intb2+2i_intab": bool(okH1),
    "H_sigma=0_implies_int_sigmasigbar=2_inta2": bool(okH5),
}
print("RESULT: " + json.dumps(out, sort_keys=True))
