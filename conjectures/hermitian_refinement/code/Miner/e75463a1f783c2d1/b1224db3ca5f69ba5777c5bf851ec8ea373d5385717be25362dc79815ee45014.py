import itertools, json, hashlib

# A vector in F_2^6 is represented by a 6-bit integer: bit r-1 is the coefficient of e_r.
def span3(b):
    a,c,d = b
    return frozenset((0,a,c,d,a^c,a^d,c^d,a^c^d))

# Exhaust every 3-element set of nonzero vectors. Every 3-dimensional subspace
# occurs as the span of one of its bases; frozenset removes duplicate spans.
subspaces = set()
for b in itertools.combinations(range(1,64), 3):
    P = span3(b)
    if len(P) == 8:  # equivalently, the three vectors are independent
        subspaces.add(P)
assert len(subspaces) == 1395

# Construct all 75 pairs (J,I), with |J|=|I|=4, and their vectors exactly as in the statement.
pairs = []
for J in itertools.combinations(range(1,7), 4):
    for I in itertools.combinations(range(1,6), 4):
        symmetric_difference = (set(J) & set(range(1,6))) ^ set(I)
        v = sum(1 << (r-1) for r in symmetric_difference)
        if 6 in J:
            v ^= 1 << 5
        pairs.append((J,I,v))
assert len(pairs) == 75

def incidence_count(P):
    return sum(v in P for _,_,v in pairs)

count20 = {P for P in subspaces if incidence_count(P) == 20}

# Construct every subspace of either form in the conclusion.
forms = set()
for i,j,k in itertools.permutations(range(1,6), 3):
    b = ((1 << (i-1)) ^ (1 << (j-1)),
         (1 << (i-1)) ^ (1 << (k-1)),
         (1 << 5) ^ sum(1 << (r-1) for r in range(1,6)))
    P = span3(b)
    assert len(P) == 8
    forms.add(P)
for i,j,k,l,m in itertools.permutations(range(1,6), 5):
    b = ((1 << (i-1)) ^ (1 << (j-1)),
         (1 << (i-1)) ^ (1 << (k-1)) ^ (1 << (l-1)) ^ (1 << (m-1)),
         (1 << 5) ^ (1 << (k-1)))
    P = span3(b)
    assert len(P) == 8
    forms.add(P)

# The decisive finite checks: no 3-space with 20 incidences is omitted from the
# list of conclusion forms, and every listed form really has 20 incidences.
assert forms <= subspaces
assert count20 <= forms
assert all(incidence_count(P) == 20 for P in forms)

# Canonical small report for audit.
canonical_counts = sorted(incidence_count(P) for P in subspaces)
digest = hashlib.sha256(bytes(canonical_counts)).hexdigest()
report = {"all_3spaces": len(subspaces), "pairs": len(pairs),
          "conclusion_forms": len(forms), "count20_spaces": len(count20),
          "count20_not_in_forms": len(count20 - forms),
          "forms_without_20": sum(incidence_count(P) != 20 for P in forms),
          "incidence_count_histogram_sha256": digest}
print("RESULT: " + json.dumps(report, sort_keys=True))