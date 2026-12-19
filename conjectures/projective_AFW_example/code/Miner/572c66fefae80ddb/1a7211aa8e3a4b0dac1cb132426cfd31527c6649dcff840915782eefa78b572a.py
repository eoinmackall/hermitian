import json

G = [[4,6,0,0],[6,4,6,4],[0,6,4,0],[0,4,0,0]]

def dot(x, y):
    return sum(x[i] * G[i][j] * y[j] for i in range(4) for j in range(4))

def q(x):
    value = dot(x, x)
    assert value % 4 == 0
    return (value // 4) % 2

# q depends only on the class modulo 2*Lambda.
for a in range(2):
    for b in range(2):
        for c in range(2):
            for d in range(2):
                x = [a,b,c,d]
                for u in range(2):
                    for v in range(2):
                        for w in range(2):
                            for z in range(2):
                                y = [x[0]+2*u, x[1]+2*v, x[2]+2*w, x[3]+2*z]
                                assert q(x) == q(y)

basis_vectors = [[1,0,0,0],[0,1,0,0],[0,0,1,0],[0,0,0,1]]
classes = []
for a in range(2):
    for b in range(2):
        for c in range(2):
            for d in range(2):
                x = [a,b,c,d]
                classes.append((x, q(x)))

zeros = []
for x, value in classes:
    if value == 0:
        zeros.append(tuple(x))

expected = [(0,0,0,0),(0,0,0,1),(1,0,1,0),(1,0,1,1)]
assert zeros == expected, (zeros, expected)
assert all(q(x) == ((x[0]+x[1]+x[2]+x[0]*x[1]+x[1]*x[2]) % 2) for x, _ in classes)

print(json.dumps({"zero_classes": zeros, "q_values_in_basis_order": [v for _,v in classes]}))
print("RESULT: " + json.dumps({"zero_classes": zeros, "all_16_values_and_representative_independence_checked": True}, sort_keys=True))