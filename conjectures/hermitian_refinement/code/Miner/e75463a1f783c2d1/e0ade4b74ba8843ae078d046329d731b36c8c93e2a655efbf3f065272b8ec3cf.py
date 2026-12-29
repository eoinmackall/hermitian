import json
import sympy as sp

I2 = sp.eye(2)
I4 = sp.eye(4)
J = sp.Matrix([[0, -1], [1, 0]])
J2 = sp.diag(J, J)
X = sp.diag(-I2, -I4, J2, J2, I2)
Y = sp.diag(-I2, I4, I4, -I4, -I2)
assert X.shape == (16, 16) and Y.shape == (16, 16)
assert X * Y == Y * X
assert Y * Y == sp.eye(16)
assert X**4 == sp.eye(16)
assert X * X == sp.diag(I2, I4, -I4, -I4, I2)

def fixed_rank(A):
    # Exact rational nullity of I-A equals the rank of the fixed submodule over Z.
    return A.rows - (sp.eye(A.rows) - A).rank()

stacked = (sp.eye(16) - X).col_join(sp.eye(16) - Y)
rank_G = 16 - stacked.rank()
values = [rank_G, fixed_rank(X), fixed_rank(X * Y), fixed_rank(X * X),
          fixed_rank(Y), fixed_rank(X * X * Y)]
expected = [0, 2, 2, 8, 8, 8]
assert values == expected, (values, expected)
blocks = [(-I2, -I2), (-I4, I4), (J2, I4), (J2, -I4), (I2, -I2)]
block_report = []
for XB, YB in blocks:
    n = XB.rows
    def fr(A):
        return n - (sp.eye(n) - A).rank()
    block_report.append([n, fr(sp.eye(n)), fr(XB), fr(XB*YB), fr(XB*XB), fr(YB), fr(XB*XB*YB)])
assert block_report == [[2,2,0,2,2,0,0], [4,4,0,0,4,4,4], [4,4,0,0,0,4,0], [4,4,0,0,0,0,4], [2,2,2,0,2,0,0]], block_report
print("RESULT: " + json.dumps({"values": values, "block_report": block_report}, sort_keys=True))