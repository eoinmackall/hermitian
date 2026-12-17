import json
from sage.all import *
rows = [(0,1,0,0),(5,-2,1,-3),(-6,-6,-6,-5),(-6,-6,-1,4)]
U = Matrix(ZZ,4,4,rows)
d = int(U.det())
assert d == 1
# rows h,g,a,b form a Z-basis of Z^4  <=>  U unimodular; also check h,g give the claimed vectors
h = vector(ZZ,rows[0]); g = vector(ZZ,rows[1])
G = Matrix(ZZ,[[4,6,0,0],[6,4,6,4],[0,6,4,0],[0,4,0,0]])
assert int((h*G)*h)==4 and int((g*G)*g)==24 and int((h*G)*g)==16
# check the two extra vectors indeed span with h,g the full lattice: inverse integral
Ui = U.inverse()
assert all(t in ZZ for t in Ui.list())
assert (U*Ui) == Matrix(ZZ,4,4,1)
print("RESULT: " + json.dumps({"detU": d, "inv_integral": True, "inverse_rows": [[int(t) for t in Ui[i]] for i in range(4)]}))
