import json
from collections import Counter

# Exact exhaustive enumeration of all F_2-subspaces of F_2^6.
# A vector is a 6-bit integer, coordinates (v1,v2,v3,e1,e2,e3).
N=6
R=frozenset(set(range(1,8)) | {1<<3,1<<4,1<<5})
assert len(R)==10 and 0 not in R

def span(generators):
    S={0}
    for x in generators:
        S.update(y^x for y in tuple(S))
    return frozenset(S)

def dimension(P):
    size=len(P)
    assert size and size&(size-1)==0
    return size.bit_length()-1

# Generate dimension d+1 subspaces by adjoining one vector to every
# dimension d subspace.  No subspace is omitted by induction.
bydim=[set() for _ in range(N+1)]
bydim[0].add(frozenset({0}))
for d in range(N):
    for P in bydim[d]:
        assert len(P)==1<<d
        for x in range(1,1<<N):
            if x not in P:
                Q=span(P|{x})
                assert len(Q)==1<<(d+1)
                bydim[d+1].add(Q)

# Gaussian binomial coefficients [6 choose k]_2 independently check completeness.
def gaussian(n,k):
    num=den=1
    for i in range(k):
        num*= (1<< (n-i))-1
        den*= (1<<(i+1))-1
    assert num%den==0
    return num//den
expected=[gaussian(N,k) for k in range(N+1)]
actual=[len(bydim[k]) for k in range(N+1)]
assert actual==expected==[1,63,651,1395,651,63,1]

# Coordinate permutations for id,a,b,ab.
def permute_vector(x,g):
    coords=[(x>>i)&1 for i in range(N)]
    if g&1:
        coords[0],coords[1]=coords[1],coords[0]
    if g&2:
        coords[3],coords[4]=coords[4],coords[3]
    return sum(c<<i for i,c in enumerate(coords))

def permute_subspace(P,g):
    return frozenset(permute_vector(x,g) for x in P)

# Check that the four maps form the stated Klein four action and preserve R.
for g in range(4):
    for h in range(4):
        for x in range(1<<N):
            assert permute_vector(permute_vector(x,g),h)==permute_vector(x,g^h)
    assert {permute_vector(x,g) for x in R}==R

all_subspaces=set().union(*bydim)
valid={P for P in all_subspaces if P.isdisjoint(R)}
assert len(valid)==776
valid_by_dim=[sum(dimension(P)==k for P in valid) for k in range(N+1)]
assert valid_by_dim==[1,53,379,343,0,0,0]

# Determine orbits directly and independently compute fixed-subspace counts.
unseen=set(valid)
orbits=[]
while unseen:
    P=next(iter(unseen))
    orbit={permute_subspace(P,g) for g in range(4)}
    assert orbit<=valid
    assert all(dimension(Q)==dimension(P) for Q in orbit)
    orbits.append(orbit)
    unseen.difference_update(orbit)
assert not unseen
orbit_counts=[sum(dimension(next(iter(O)))==k for O in orbits) for k in range(N+1)]
assert len(orbits)==278
assert orbit_counts==[1,28,139,110,0,0,0]

fixed_by_dim=[]
for g in range(4):
    fixed=[P for P in valid if permute_subspace(P,g)==P]
    counts=[sum(dimension(P)==k for P in fixed) for k in range(N+1)]
    fixed_by_dim.append(counts)
# Burnside, separately in each dimension, as an independent orbit-count check.
for k in range(N+1):
    assert sum(row[k] for row in fixed_by_dim)%4==0
    assert sum(row[k] for row in fixed_by_dim)//4==orbit_counts[k]

result={
 'all_subspaces_by_dim':actual,
 'valid_subspaces_by_dim':valid_by_dim,
 'fixed_valid_by_dim_id_a_b_ab':fixed_by_dim,
 'orbits_by_dim':orbit_counts,
 'orbit_count':len(orbits),
 'orbit_sizes':dict(sorted(Counter(len(O) for O in orbits).items())),
}
print('RESULT: '+json.dumps(result,sort_keys=True))