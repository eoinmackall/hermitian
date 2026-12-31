import itertools, json

G = matrix(ZZ, [[0,4,0,0,0,0],[4,-4,0,0,0,0],[0,0,-4,0,0,0],[0,0,0,-4,0,0],[0,0,0,0,4,0],[0,0,0,0,0,4]])

def count_case(bits):
    a,c,d,p,q = bits
    r = vector(ZZ, [a,0,c,d,p,q])
    j = next(i for i in range(6) if r[i] == 1)
    P = matrix(QQ, 6, 6)
    for i in range(6):
        if i != j:
            P[i,i] = 1
    for i in range(6):
        P[i,j] = QQ(int(r[i]))/2
    L = P.transpose()*G*P
    assert all(x in ZZ for x in L.list())
    assert all(int(L[i,i]) % 2 == 0 for i in range(6))
    L = matrix(ZZ, L)
    assert abs(L.det()) == 1024
    D,U,V = L.smith_form()
    assert D == U*L*V
    Ui = U.inverse()
    Linv = L.inverse()
    total = 0
    ones = 0
    for coords in itertools.product(*[range(int(D[i,i])) for i in range(6)]):
        if any((2*coords[i]) % int(D[i,i]) != 0 for i in range(6)):
            continue
        d = vector(ZZ, list(coords))
        n = Ui*d
        val = QQ(n.dot_product(Linv*n))
        total += 1
        if (val-1)/2 in ZZ:
            ones += 1
    assert total == 64
    expected = 16 if bits == (1,1,1,1,1) else 32
    assert ones == expected
    return {'bits': ''.join(str(int(x)) for x in bits), 'total_2_torsion': int(total), 'q_equals_1': int(ones)}

cases = []
for bits in itertools.product((0,1), repeat=5):
    a,c,d,p,q = bits
    if (c+d == 1 and p+q == 1) or (c == d == p == q == 1):
        cases.append(bits)
assert len(cases) == 10
assert (0,1,1,1,1) in cases
assert (1,1,1,1,1) in cases
results = [count_case(bits) for bits in cases]
assert len(results) == 10
print('RESULT: ' + json.dumps({'case_count': len(results), 'counts': results}, sort_keys=True))