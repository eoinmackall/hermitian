import itertools, json

# Coordinates are represented by bit masks; bit i-1 is coordinate i.
def mask(coords):
    return sum(1 << (i - 1) for i in coords)

def span_of_triple(bs):
    span = {0}
    for b in bs:
        span |= {x ^ b for x in list(span)}
    return frozenset(span)

# Every 3-dimensional subspace of F_2^6 has a basis among these triples.
subspaces = set()
for bs in itertools.combinations(range(1, 64), 3):
    P = span_of_triple(bs)
    if len(P) == 8:
        subspaces.add(P)
subspaces = sorted(subspaces, key=lambda P: sorted(P))
assert len(subspaces) == 1395  # Gaussian binomial [6 choose 3]_2

Js = list(itertools.combinations(range(1, 7), 4))
Is = [()] + [tuple(x for x in range(1, 6) if x != c) for c in range(1, 6)]
S = {c: tuple(x for x in range(1, 6) if x != c) for c in range(1, 6)}
u = {J: mask(J) for J in Js}
w = {I: mask(I) for I in Is}

# t_{J,I}, using bit positions h_1,...,h_5,x_1,...,x_5,gamma,phi,delta.
def tvec(J, I):
    symmetric_difference = (set(J) & set(range(1, 6))) ^ set(I)
    gamma = int(6 in J)
    phi = int(I == S[4] or I == S[5])
    delta = int(3 in I)
    return (mask(symmetric_difference) | (w[I] << 5) |
            (gamma << 10) | (phi << 11) | (delta << 12))

def rank2(values):
    pivots = {}
    for value in values:
        x = value
        while x:
            p = x.bit_length() - 1
            if p in pivots:
                x ^= pivots[p]
            else:
                pivots[p] = x
                break
    return len(pivots)

def compatible(a, b):
    J, I = a
    K, L = b
    return (len(set(J) & set(K)) + len(set(I) & set(L))) % 2 == 0

clique_count = 0
max_clique_size = 0
max_t_rank = 0
candidate_count_distribution = {}

for P in subspaces:
    # Since P is a subspace, v_{J,I}=u_J+w_I is automatically in P.
    candidates = [(J, I) for J in Js for I in Is
                  if u[J] in P and w[I] in P]
    assert all((u[J] ^ w[I]) in P for J, I in candidates)
    candidate_count_distribution[len(candidates)] = candidate_count_distribution.get(len(candidates), 0) + 1
    n = len(candidates)
    assert n <= 15
    adj = [0] * n
    for i in range(n):
        for j in range(i):
            if compatible(candidates[i], candidates[j]):
                adj[i] |= 1 << j
                adj[j] |= 1 << i

    # Enumerate every clique of the compatibility graph.  Each clique is a
    # possible F; maximality is not needed because rank can only drop when
    # passing to a subset, but all cliques are checked anyway.
    def visit(clique, remaining):
        global clique_count, max_clique_size, max_t_rank
        clique_count += 1
        max_clique_size = max(max_clique_size, len(clique))
        values = [tvec(*candidates[i]) for i in clique]
        r = rank2(values)
        max_t_rank = max(max_t_rank, r)
        assert r <= 3, (sorted(P), [candidates[i] for i in clique], r)
        while remaining:
            i = (remaining & -remaining).bit_length() - 1
            remaining &= ~(1 << i)
            visit(clique + [i], remaining & adj[i])
    visit([], (1 << n) - 1)

assert max_t_rank == 3
assert max_clique_size == 6
print('subspaces:', len(subspaces))
print('candidate-count distribution:', sorted(candidate_count_distribution.items()))
print('cliques checked:', clique_count)
print('maximum clique size:', max_clique_size)
print('maximum t-rank:', max_t_rank)
print('RESULT: ' + json.dumps({'subspaces': len(subspaces), 'cliques_checked': clique_count, 'max_clique_size': max_clique_size, 'max_t_rank': max_t_rank}, sort_keys=True))