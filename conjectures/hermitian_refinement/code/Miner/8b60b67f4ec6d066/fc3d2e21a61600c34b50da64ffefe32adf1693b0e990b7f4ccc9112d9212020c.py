import itertools, json
# Coordinates of B[2]: D1,D2,H1..H5,2X1..2X5,2C,4C'.
names = ['D1','D2'] + [f'H{i}' for i in range(1,6)] + [f'X{i}' for i in range(1,6)] + ['C','Cprime']
assert len(names) == 14

def coord(terms):
    v = [0]*14
    for name in terms:
        v[names.index(name)] ^= 1
    return tuple(v)

def t(J,I):
    terms = [f'H{j}' for j in J if j <= 5]
    if 6 in J: terms.append('C')
    for k in I: terms.extend((f'H{k}', f'X{k}'))
    if frozenset(I) in {frozenset({1,2,3,4}), frozenset({1,2,3,5})}: terms.append('Cprime')
    if 3 in I: terms.append('D1')
    return coord(terms)

def ev(S): return tuple(int(i in S) for i in range(1,7))
def add(x,y): return tuple(a^b for a,b in zip(x,y))
def support(v): return frozenset(i+1 for i,a in enumerate(v) if a)
A1 = ev({2,3,4,5}); A3 = ev({1,2,4,5}); v = ev({1,6})
P = {(0,)*6}
for g in (A1,A3,v): P |= {add(x,g) for x in list(P)}
assert len(P) == 8
weight4 = sorted(sorted(support(x)) for x in P if sum(x) == 4)
assert weight4 == [[1,2,4,5],[2,3,4,5],[2,4,5,6]]
Js = [set(J) for J in itertools.combinations(range(1,7),4) if ev(J) in P]
Is = [set(I) for I in itertools.combinations(range(1,6),4) if ev(I) in P]
canon = lambda ss: sorted(sorted(s) for s in ss)
assert canon(Js) == [[1,2,4,5],[2,3,4,5],[2,4,5,6]]
assert canon(Is) == [[1,2,4,5],[2,3,4,5]]
pairs = [(J,I) for J in Js for I in Is]
assert len(pairs) == 6
vectors = [t(J,I) for J,I in pairs]
# Exact subset-sum span, with all vectors interpreted in B[2].
span = {(0,)*14}
for x in vectors:
    span |= {add(a,x) for a in list(span)}
assert len(span) == 16
# Check the six displayed formulas and the four generators T1..T4.
def T(terms): return coord(terms)
T1 = T(['D1','X2','X3','X4','X5'])
T2 = T(['H1','H3','X1','X2','X4','X5'])
T3 = T(['X1','X2','X4','X5'])
T4 = T(['D1','H3','C','X2','X3','X4','X5'])
p={2,3,4,5}; q={1,2,4,5}; r={2,4,5,6}; a={2,3,4,5}; b={1,2,4,5}
expected = [T1,T2,add(add(T1,T2),T3),T3,T4,add(add(T1,T2),T4)]
ordered = [t(p,a),t(p,b),t(q,a),t(q,b),t(r,a),t(r,b)]
assert ordered == expected
# Independence of T1,T2,T3,T4 by brute force over all 16 coefficient tuples.
ts = [T1,T2,T3,T4]
for bits in itertools.product((0,1), repeat=4):
    value = (0,)*14
    for bit,x in zip(bits,ts):
        if bit: value = add(value,x)
    assert bits == (0,0,0,0) or any(value)
result = {'admissible_J': canon(Js), 'admissible_I': canon(Is), 'generator_count': len(vectors), 'span_size': len(span), 'dimension': 4, 'six_generators_match_displayed_formulas': True, 'T1_to_T4_independent': True}
print('RESULT: ' + json.dumps(result, sort_keys=True))