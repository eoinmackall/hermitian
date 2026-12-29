import json

# Basis of R: C_{1,k} for k=0,1,2,3 and C_{j,k} for j=2,...,6, k=1,2,3.
basis = [(1,k) for k in range(4)] + [(j,k) for j in range(2,7) for k in range(1,4)]
assert len(basis) == 19 and len(set(basis)) == 19
alpha = {1:1, 2:0, 3:1, 4:1, 5:1, 6:2}
beta  = {1:0, 2:1, 3:1, 4:2, 5:3, 6:1}

def as_set(terms):
    # Mod 2: terms occur with multiplicity, so cancel pairs.
    out = set()
    for term in terms:
        if term in out:
            out.remove(term)
        else:
            out.add(term)
    return frozenset(out)

def shift_term(term, amount):
    j,k = term
    return (j, (k + amount) % 4)

def action_terms(terms, shifts):
    return [shift_term(t, shifts[t[0]]) for t in terms]

def reduce_basis(terms):
    # For j>=2, C_{j,0}=f-C_{j,1}-C_{j,2}-C_{j,3}, and f=sum_k C_{1,k}.
    # Mod 2 this gives the displayed reduction, with signs irrelevant.
    result = []
    f_coeff = 0
    for j,k in terms:
        if j >= 2 and k == 0:
            f_coeff += 1
            result += [(j,l) for l in (1,2,3)]
        else:
            result.append((j,k))
    if f_coeff % 2:
        result += [(1,k) for k in range(4)]
    return as_set(result)

def translate(terms, table, power=1):
    return reduce_basis(action_terms(terms, {j:power*a % 4 for j,a in table.items()}))

rP = as_set([(1,1),(3,1),(4,1),(5,1),(6,1),(6,3)])
rQ = as_set([(2,1),(3,1),(4,1),(4,3),(5,3),(6,1)])
assert rP <= set(basis) and rQ <= set(basis)

u = as_set(list(rP) + list(translate(rP, alpha, 2)))
v = as_set(list(rQ) + list(translate(rQ, beta, 2)))
uzv = as_set(list(u)+list(v))
span = {frozenset(), u, v, uzv}
assert rP not in span
# Independent direct coordinate checks for all four possible kernel vectors.
assert rP != frozenset()
assert rP != u and (6,1) in rP and (6,1) not in u
assert rP != v and (1,1) in rP and (1,1) not in v
assert rP != uzv and (3,1) in rP and (3,1) not in uzv
# Check the intermediate translated vectors used in the calculation.
tp2 = translate(rP, alpha, 2)
tq2 = translate(rQ, beta, 2)
assert tp2 == as_set([(1,3),(3,3),(4,3),(5,3),(6,1),(6,3)])
assert tq2 == as_set([(2,3),(3,3),(4,1),(4,3),(5,1),(6,3)])
assert u == as_set([(1,1),(1,3),(3,1),(3,3),(4,1),(4,3),(5,1),(5,3)])
assert v == as_set([(2,1),(2,3),(3,1),(3,3),(5,1),(5,3),(6,1),(6,3)])
assert uzv == as_set([(1,1),(1,3),(2,1),(2,3),(4,1),(4,3),(6,1),(6,3)])

result = {
  'rP': sorted(rP),
  '4xP_mod_2R': sorted(u),
  '4xQ_mod_2R': sorted(v),
  'u_plus_v': sorted(uzv),
  'rP_in_span': rP in span,
  'basis_size': len(basis),
}
print('RESULT: ' + json.dumps(result, sort_keys=True))