import json

# eta = exp(pi*i/8), so every summand is eta^k with k read modulo 16.
def eta_sum(exponents):
    counts = [0] * 16
    for k in exponents:
        counts[k % 16] += 1
    return tuple(counts)

def completed_sum(base, shift):
    # Multiplication by eta^shift.
    out = [0] * 16
    for k, multiplicity in enumerate(base):
        out[(k + shift) % 16] += multiplicity
    return tuple(out)

def reduced_counts(counts):
    # Use eta^(k+8) = -eta^k to reduce to a signed count vector on k=0,...,7.
    out = [0] * 8
    for k, multiplicity in enumerate(counts):
        out[k % 8] += multiplicity if k < 8 else -multiplicity
    return tuple(out)

T4 = eta_sum([-2*a*a for a in range(4)])
T8 = eta_sum([-b*b for b in range(8)])
assert reduced_counts(T4) == (0, 0, 0, 0, 0, 0, -2, 0)
assert reduced_counts(T8) == (2, 0, 0, 0, -2, 0, 0, 0)

# Exact completion identities for every c,d in Z/4Z.
for c in range(4):
    direct = eta_sum([-2*a*a + 4*c*a for a in range(4)])
    assert direct == completed_sum(T4, 2*c*c)
for d in range(4):
    direct = eta_sum([-b*b + 4*d*b for b in range(8)])
    assert direct == completed_sum(T8, 4*d*d)

print("RESULT: " + json.dumps({
    "reduced_T4": reduced_counts(T4),
    "reduced_T8": reduced_counts(T8),
    "completion_ids_checked": "all c,d modulo 4"
}, sort_keys=True))