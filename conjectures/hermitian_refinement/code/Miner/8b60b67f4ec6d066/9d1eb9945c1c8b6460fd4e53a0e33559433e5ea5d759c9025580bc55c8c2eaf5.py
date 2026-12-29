import itertools, json
names = ['C','D','E','G','J']
terms = {
 'C': [(1,1),(3,1),(4,1),(5,1),(6,1),(6,3)],
 'D': [(2,1),(3,1),(4,1),(4,3),(5,3),(6,1)],
 'E': [(1,0),(1,1),(1,2),(1,3),(3,1),(4,1),(4,2),(5,0),(6,1),(6,2)],
 'G': [(2,1),(2,2),(3,1),(3,2),(5,2),(5,3),(6,1),(6,2)],
 'J': [(3,1),(3,2),(5,1),(5,2),(6,1),(6,3)]}

def mask(ts):
    m = 0
    for j,k in ts:
        m ^= 1 << (4*(j-1)+k)
    return m
M = {n: mask(terms[n]) for n in names}

def phi(m):
    out = 0
    for j in range(6):
        row = (m >> (4*j)) & 15
        out |= ((row.bit_count() & 1) << j)
    for j,col in [(1,6),(5,7)]:
        row = (m >> (4*j)) & 15
        bit = int(bool(row & 1) ^ bool(row & 4))
        out |= bit << col
    return out
P = {n: phi(M[n]) for n in names}
assert P == {'C':29, 'D':54, 'E':148, 'G':192, 'J':0}
# The five quotient relations s_j+s_1, j=2,...,6.
rels = []
for j in range(1,6):
    r = 0
    for k in range(4):
        r |= (1 << (4*j+k)) ^ (1 << k)
    rels.append(r)
assert all(phi(r) == 0 for r in rels)

def span(vs):
    out = [0]
    for v in vs:
        out += [x ^ v for x in list(out)]
    return out

def rank(vs):
    basis = {}
    for v in vs:
        x = v
        while x:
            p = x.bit_length()-1
            if p in basis:
                x ^= basis[p]
            else:
                basis[p] = x
                break
    return len(basis)
# C,D,E,G,J are independent modulo the five relations.
assert rank(rels + [M[n] for n in names]) == 10
# The four nonzero Phi vectors are independent.
assert rank([P[n] for n in ['C','D','E','G']]) == 4

def combination(coeffs):
    m = 0
    for b,n in zip(coeffs,names):
        if b:
            m ^= M[n]
    return m

def exists_equation(coeffs_a, coeffs_c):
    pa = phi(combination(coeffs_a))
    pc = phi(combination(coeffs_c))
    for s,t,d in itertools.product([0,1], repeat=3):
        if pa ^ (s*P['C']) ^ (t*P['E']) == 0:
            if pc ^ (t*P['G']) ^ (d*P['D']) == 0:
                return True
    return False

checked = 0
for a in itertools.product([0,1], repeat=5):
    for c in itertools.product([0,1], repeat=5):
        actual = exists_equation(a,c)
        claimed = (a[1] == 0 and a[3] == 0 and c[0] == 0 and c[2] == 0 and a[2] == c[3])
        assert actual == claimed, (a,c,actual,claimed)
        checked += 1
assert checked == 1024
print('RESULT: ' + json.dumps({'checked_pairs':checked,'phi':P,'relations_descend':True,'generators_independent':True,'four_phi_vectors_independent':True}, sort_keys=True))