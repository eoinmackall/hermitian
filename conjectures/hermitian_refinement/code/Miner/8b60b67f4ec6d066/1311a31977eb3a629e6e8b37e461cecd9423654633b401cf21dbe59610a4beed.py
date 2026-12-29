import itertools
import json

bits = (0, 1)
expected = [
    ((1, 0), (0, 1), (1, 1)),
    ((1, 0), (1, 1), (0, 1)),
    ((0, 1), (1, 0), (1, 1)),
    ((0, 1), (1, 1), (1, 0)),
    ((1, 1), (1, 0), (0, 1)),
    ((1, 1), (0, 1), (1, 0)),
]

def brace(data):
    eps1, eta1, eps2, eta2, eps3, eta3 = data
    return ((eps1, eta1), (eps2, eta2), (eps3, eta3))

def admissible(data):
    eps1, eta1, eps2, eta2, eps3, eta3 = data
    return (
        (eps3 - eps1 - eps2) % 2 == 0
        and (eta3 - eta1 - eta2) % 2 == 0
        and all(pair != (0, 0) for pair in brace(data))
    )

actual = [brace(data) for data in itertools.product(bits, repeat=6) if admissible(data)]
assert len(actual) == len(set(actual)) == 6
assert sorted(actual) == sorted(expected)
assert all(admissible(tuple(x for pair in triples for x in pair)) for triples in expected)
print("RESULT: " + json.dumps({"checked_binary_tuples": 64, "number_of_solutions": len(actual), "solutions_match_exactly": True}, sort_keys=True))