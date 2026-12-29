import json

# Coordinates are indexed by (j,k), with j=1,...,6 and k=0,1,2,3.
def basis(j, k):
    return 1 << ((j - 1) * 4 + k)

def vec(*terms):
    out = 0
    for term in terms:
        out ^= basis(*term)
    return out

def s(j):
    out = 0
    for k in range(4):
        out ^= basis(j, k)
    return out

def parity(mask, indices):
    return sum((mask >> i) & 1 for i in indices) % 2

def coord_index(j, k):
    return (j - 1) * 4 + k

def L(mask):
    row_sums = [parity(mask, [coord_index(j, k) for k in range(4)]) for j in range(1, 7)]
    even_2 = parity(mask, [coord_index(2, k) for k in (0, 2)])
    even_6 = parity(mask, [coord_index(6, k) for k in (0, 2)])
    return tuple(row_sums + [even_2, even_6])

C = vec((1,1),(3,1),(4,1),(5,1),(6,1),(6,3))
D = vec((2,1),(3,1),(4,1),(4,3),(5,3),(6,1))
E = s(1) ^ vec((3,1),(4,1),(4,2),(5,0),(6,1),(6,2))
G = vec((2,1),(2,2),(3,1),(3,2),(5,2),(5,3),(6,1),(6,2))
J = vec((3,1),(3,2),(5,1),(5,2),(6,1),(6,3))

expected_C = (1,0,1,1,1,0,0,0)
expected_E = (0,0,1,0,1,0,0,1)
expected_G = (0,0,0,0,0,0,1,1)
expected_D = (0,1,1,0,1,1,0,0)
zero8 = (0,0,0,0,0,0,0,0)

# The five quotient relations are sent to zero, so L descends to Phi.
relation_images = [L(s(j) ^ s(1)) for j in range(2, 7)]
assert relation_images == [zero8] * 5

images = {'C': L(C), 'D': L(D), 'E': L(E), 'G': L(G), 'J': L(J)}
assert images['C'] == expected_C
assert images['E'] == expected_E
assert images['J'] == zero8
assert images['G'] == expected_G
assert images['D'] == expected_D

# Exhaustive check over all 16 F_2-linear combinations of Phi(C),Phi(E),Phi(G),Phi(D).
independent_images = [images[name] for name in ('C','E','G','D')]
nonzero_combination = None
for coefficients in range(16):
    combination = [0] * 8
    for i, image in enumerate(independent_images):
        if (coefficients >> i) & 1:
            combination = [(a ^ b) for a, b in zip(combination, image)]
    if any(combination) and coefficients == 0:
        raise AssertionError('zero combination error')
    if not any(combination) and coefficients != 0:
        nonzero_combination = coefficients
assert nonzero_combination is None

result = {
    'relation_images': [list(x) for x in relation_images],
    'images': {name: list(value) for name, value in images.items()},
    'independent_C_E_G_D': True,
}
print('RESULT: ' + json.dumps(result, sort_keys=True))
