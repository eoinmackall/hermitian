import itertools, json
from collections import Counter, defaultdict

Js = [tuple(j) for j in itertools.combinations(range(1, 7), 4)]
Is = [tuple(i) for i in itertools.combinations(range(1, 6), 4)]
assert len(Js) == 15 and len(Is) == 5
pair_counts = Counter()
total = 0
labels = 0
for J in Js:
    for I in Is:
        c = len(set(J) & set(I))
        pair_counts[c] += 1
        # Canonical invariant: signs outside the intersection, and products inside it.
        invariants = set()
        for eps_values in itertools.product((-1, 1), repeat=4):
            eps = dict(zip(J, eps_values))
            for rho_values in itertools.product((-1, 1), repeat=4):
                rho = dict(zip(I, rho_values))
                labels += 1
                inv = (
                    tuple(eps[k] for k in J if k not in I),
                    tuple(rho[k] for k in I if k not in J),
                    tuple(eps[k] * rho[k] for k in J if k in I),
                )
                invariants.add(inv)
        assert len(invariants) == 2 ** (8 - c)
        total += len(invariants)
assert pair_counts == Counter({2: 30, 3: 40, 4: 5})
assert labels == 75 * 256
assert total == 3280
print("RESULT: " + json.dumps({"total": total, "pair_counts_by_intersection": dict(sorted(pair_counts.items())), "labels_checked": labels}, sort_keys=True))