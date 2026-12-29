import json

names = [f'H{i}' for i in range(1, 6)] + [f'X{i}' for i in range(1, 6)] + ['E', 'D', 'C', "C'"]
orders = {n: (2 if n == 'D' else 8 if n in ('C', "C'") else 4) for n in names}

def el(**kw):
    return {k: v % orders[k] for k, v in kw.items() if v % orders[k] != 0}

def add(*es):
    out = {}
    for e in es:
        for k, v in e.items():
            out[k] = (out.get(k, 0) + v) % orders[k]
    return {k: v for k, v in out.items() if v}

def neg(e):
    return {k: (-v) % orders[k] for k, v in e.items() if (-v) % orders[k] != 0}

def mul(n, e):
    return {k: (n * v) % orders[k] for k, v in e.items() if (n * v) % orders[k] != 0}

def sub(a, b):
    return add(a, neg(b))

def gen(n):
    return el(**{n: 1})

H = {i: gen(f'H{i}') for i in range(1, 6)}
X = {i: gen(f'X{i}') for i in range(1, 6)}
E, D, C, Cp = gen('E'), gen('D'), gen('C'), gen("C'")

x_images = {}
for i in range(1, 6):
    x_images[f'H{i}'] = H[i]
x_images['E'] = add(D, E, mul(2, H[2]))
x_images['D'] = add(D, mul(2, H[3]))
x_images['C'] = C
x_images["C'"] = neg(Cp)
x_images['X1'] = add(neg(X[1]), H[1], D)
x_images['X2'] = add(neg(X[2]), D, mul(2, H[1]), mul(3, H[2]))
x_images['X3'] = add(neg(X[3]), D, E, mul(2, H[1]), mul(3, H[3]))
x_images['X4'] = add(neg(X[4]), H[4])
x_images['X5'] = add(neg(X[5]), H[5])

y_images = {}
for i in range(1, 6):
    y_images[f'H{i}'] = neg(H[i])
    y_images[f'X{i}'] = sub(X[i], H[i])
y_images['E'] = E
y_images['D'] = D
y_images['C'] = neg(C)
y_images["C'"] = Cp

def apply(images, e):
    return add(*[mul(v, images[k]) for k, v in e.items()])

# Test the order relation on the assigned image itself, not on the source generator.
for n in names:
    assert not mul(orders[n], x_images[n]), ('x order', n)
    assert not mul(orders[n], y_images[n]), ('y order', n)

# Both maps preserve the defining relation r = 2E - 2H_3 in T.
r = sub(mul(2, E), mul(2, H[3]))
assert not sub(apply(x_images, r), r)
assert not sub(apply(y_images, r), r)

# Check the group relations on every generator in the direct sum T.
for n in names:
    g = gen(n)
    x2g = apply(x_images, apply(x_images, g))
    x4g = apply(x_images, apply(x_images, x2g))
    assert not sub(x4g, g), ('x^4', n, x4g, g)
    y2g = apply(y_images, apply(y_images, g))
    assert not sub(y2g, g), ('y^2', n, y2g, g)
    xy = apply(x_images, apply(y_images, g))
    yx = apply(y_images, apply(x_images, g))
    assert not sub(xy, yx), ('commute', n, xy, yx)

result = {'ok': True, 'generator_count': len(names), 'order_checks': 2 * len(names), 'relation_preserved': True, 'x4': True, 'y2': True, 'commute': True}
print(json.dumps(result, sort_keys=True))
print('RESULT: ' + json.dumps(result, sort_keys=True))