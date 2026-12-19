import json

G = [[4, 6, 0, 0],
     [6, 4, 6, 4],
     [0, 6, 4, 0],
     [0, 4, 0, 0]]
f = [4, -2, 2, -3]
U = [7, 1, 7, 2]

# Exact integer matrix products.
GU = [sum(G[i][j] * U[j] for j in range(4)) for i in range(4)]
f_dot_U = sum(f[i] * GU[i] for i in range(4))
assert GU == [34, 96, 34, 4]
assert all(value % 2 == 0 for value in GU)
assert f_dot_U == 0

result = {"GU": GU, "f_dot_U": f_dot_U}
print("RESULT: " + json.dumps(result, sort_keys=True))