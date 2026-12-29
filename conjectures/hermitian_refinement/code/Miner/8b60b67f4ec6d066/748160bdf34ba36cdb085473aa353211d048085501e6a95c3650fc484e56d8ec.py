import itertools, json

def rank_f2(vectors):
    basis = {}
    for vector in vectors:
        x = vector
        while x:
            pivot = x.bit_length() - 1
            if pivot in basis:
                x ^= basis[pivot]
            else:
                basis[pivot] = x
                break
    return len(basis)

def bit(j):
    return 1 << (j - 1)

def v(J, I):
    # Coordinates in the basis 2H_1,...,2H_5,4C of U.
    x = 0
    for j in ((J & {1,2,3,4,5}) ^ I):
        x ^= bit(j)
    if 6 in J:
        x ^= bit(6)
    return x

Js = [frozenset(c) for c in itertools.combinations(range(1,7), 4)]
Is = [frozenset(c) for c in itertools.combinations(range(1,6), 4)]
checked = 0
for I in Is:
    vectors = [v(J, I) for J in Js]
    assert len(set(vectors)) == 15
    for indices in itertools.combinations(range(15), 7):
        assert rank_f2([vectors[i] for i in indices]) >= 4
        checked += 1
print('checked seven-element families:', checked)
print('RESULT: ' + json.dumps({'checked_seven_element_families': checked, 'conclusion': 'every seven vectors have rank at least 4 for every I'}, sort_keys=True))