import itertools, json
# Bit i (i=0,...,4) is e_{i+1}; bit 5 is e_6.
Jsets=[frozenset(J) for J in itertools.combinations(range(6),4)]
Isets=[frozenset(I) for I in itertools.combinations(range(5),4)]
assert (len(Jsets),len(Isets))==(15,5)

def vector(J,I):
    support=(J & frozenset(range(5))).symmetric_difference(I)
    x=sum(1<<i for i in support)
    return x | (32 if 5 in J else 0)

def N(P):
    return sum(vector(J,I) in P for J in Jsets for I in Isets)

# Every triple of nonzero vectors is tried, so this cannot miss a 3-space.
subspaces=set()
for a,b,c in itertools.combinations(range(1,64),3):
    P=frozenset((0,a,b,c,a^b,a^c,b^c,a^b^c))
    if len(P)==8 and 32 in P:
        subspaces.add(P)
assert len(subspaces)==155
selected={P for P in subspaces if N(P)==11}
assert len(selected)==25

def sigma_vector(x,sigma):
    y=x & 32
    for i in range(5):
        if x & (1<<i):
            y |= 1<<sigma[i]
    return y

def sigma_space(P,sigma):
    return frozenset(sigma_vector(x,sigma) for x in P)

perms=list(itertools.permutations(range(5)))
assert len(perms)==120
# Directly verify equivariance of the defining count on every enumerated space.
for P in subspaces:
    for sigma in perms:
        assert N(P)==N(sigma_space(P,sigma))

remaining=set(selected)
orbits=[]
while remaining:
    P=min(remaining,key=lambda Q:tuple(sorted(Q)))
    O={sigma_space(P,sigma) for sigma in perms}
    assert O <= selected
    orbits.append(O)
    remaining-=O
assert not remaining
sizes=sorted(map(len,orbits))
assert sizes==[10,15]
assert sum(sizes)==25

# Independent representative checks: these are the two orbit representatives.
def span(basis):
    out={0}
    for b in basis:
        out |= {x^b for x in list(out)}
    return frozenset(out)
P10=span([3,5,32])       # <e1+e2, e1+e3, e6>
P15=span([7,25,32])      # <e1+e2+e3, e1+e4+e5, e6>
assert P10 in selected and P15 in selected
assert any(P10 in O and len(O)==10 for O in orbits)
assert any(P15 in O and len(O)==15 for O in orbits)
stabilizers=sorted(sum(sigma_space(P,sigma)==P for sigma in perms) for P in (P10,P15))
assert stabilizers==[8,12]  # sorted orders; orbit sizes are 120/order
print('RESULT: '+json.dumps({'all_3spaces_containing_e6':155,'N_equals_11':25,'orbit_sizes':sizes,'representative_bitmasks':[sorted(P10),sorted(P15)],'stabilizer_orders':stabilizers},sort_keys=True))