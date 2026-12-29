import itertools, json

# Vectors of E=F_2^6 are bitmasks; bit i-1 corresponds to e_i.
def wt(x):
    return x.bit_count()

def subspace_nonzero(a,b):
    return (a,b,a^b)

def canonical_P(a,b):
    return frozenset(subspace_nonzero(a,b))

def proj(x):
    return x & 31  # kill bit 6

def mu(P):
    Q = {proj(x) for x in P}
    assert len(Q) == 3 and 0 not in Q
    return tuple(sorted(wt(x) for x in Q))

def permute(x, sigma):
    # sigma is a tuple giving the image indices of 1,...,5; index 6 is fixed.
    y = x & 32
    for i in range(1,6):
        if x & (1 << (i-1)):
            y |= 1 << (sigma[i-1]-1)
    return y

perms = list(itertools.permutations(range(1,6)))
def orbit(P):
    seen = set()
    stack = [P]
    while stack:
        T = stack.pop()
        if T in seen:
            continue
        seen.add(T)
        for sigma in perms:
            U = frozenset(permute(x,sigma) for x in T)
            if U not in seen:
                stack.append(U)
    return seen

def vectors(P):
    return sorted(P)

def fmt(x):
    return '+'.join('e'+str(i) for i in range(1,7) if x & (1 << (i-1)))

def fmtP(P):
    return '{'+', '.join(fmt(x) for x in vectors(P))+'}'

allowed = {(2,3,3),(1,4,5),(2,3,5),(2,4,4),(3,3,4)}
all_P = set()
for a in range(1,64):
    for b in range(a+1,64):
        if b != a and (a^b) not in (0,a,b):
            all_P.add(canonical_P(a,b))
assert len(all_P) == 651
filtered = {P for P in all_P if 32 not in P and not all(x < 32 for x in P) and mu(P) in allowed}
assert len({mu(P) for P in filtered}) == 5

# Parse the twelve claimed generators, directly as bitmasks.
def mask(terms):
    return sum(1 << (i-1) for i in terms)
reps = [
    [mask([1,2]),mask([2,3,4,6])],
    [mask([2,3,4]),mask([1,2,6])],
    [mask([1]),mask([2,3,4,5,6])],
    [mask([2,3,4,5]),mask([1,6])],
    [mask([1,2,3,4,5]),mask([1,6])],
    [mask([1,2]),mask([3,4,5,6])],
    [mask([3,4,5]),mask([1,2,6])],
    [mask([1,2,3,4,5]),mask([1,2,6])],
    [mask([1,2]),mask([2,3,4,5,6])],
    [mask([2,3,4,5]),mask([1,2,6])],
    [mask([1,2,3]),mask([3,4,5,6])],
    [mask([1,2,4,5]),mask([1,2,3,6])],
]
repPs = [canonical_P(a,b) for a,b in reps]
assert len(set(repPs)) == 12
assert all(P in filtered for P in repPs)
rep_data = []
covered = set()
for i,P in enumerate(repPs,1):
    O = orbit(P)
    assert O <= filtered
    assert not (covered & O)
    covered |= O
    rep_data.append({'i':i,'P':fmtP(P),'mu':mu(P),'size':len(O)})
assert covered == filtered, (len(covered),len(filtered),len(filtered-covered))
expected_sizes = [30,60,5,5,5,10,10,10,10,20,30,15]
assert [d['size'] for d in rep_data] == expected_sizes
assert sum(expected_sizes) == len(filtered)
result = {'total_2d_subspaces':len(all_P),'filtered_count':len(filtered),'orbits':rep_data,
          'all_assertions_passed':True}
print('RESULT: '+json.dumps(result,sort_keys=True))