import itertools, json, hashlib

# Exhaustive exact check over all matrices with entries in Z/8Z.
def det2(M):
    return (M[0][0]*M[1][1] - M[0][1]*M[1][0]) % 8

def matvec(M, b):
    return ((M[0][0]*b[0] + M[0][1]*b[1]) % 8,
            (M[1][0]*b[0] + M[1][1]*b[1]) % 8)

def Q(b):
    # Q(b) modulo 16 represents -8*q(b); this is independent of representatives.
    return (b[0]*b[0] + b[1]*b[1]) % 16

vectors = list(itertools.product(range(8), repeat=2))
all_matrices = []
for entries in itertools.product(range(8), repeat=4):
    M = (entries[:2], entries[2:])
    if det2(M) % 2 == 1:  # determinant is a unit exactly when it is odd
        all_matrices.append(M)

preserving = []
for M in all_matrices:
    if all(Q(matvec(M, b)) == Q(b) for b in vectors):
        preserving.append(M)

expected = []
for eps in (-1, 1):
    for delta in (-1, 1):
        expected.extend([
            ((eps % 8, 0), (0, delta % 8)),
            ((0, eps % 8), (delta % 8, 0)),
            ((eps % 8, 4), (4, delta % 8)),
            ((4, eps % 8), (delta % 8, 4)),
        ])
expected = sorted(set(expected))

assert len(all_matrices) == 1536
assert len(vectors) == 64
assert len(expected) == 16
assert sorted(preserving) == expected

canonical = json.dumps(sorted(preserving), sort_keys=True).encode()
print('GL(2,Z/8Z):', len(all_matrices), '; q-preserving:', len(preserving), '; expected:', len(expected))
print('SHA256:', hashlib.sha256(canonical).hexdigest())
print('RESULT: ' + json.dumps({'gl_count': len(all_matrices), 'preserving_count': len(preserving), 'exact_match': True, 'sha256': hashlib.sha256(canonical).hexdigest()}, sort_keys=True))