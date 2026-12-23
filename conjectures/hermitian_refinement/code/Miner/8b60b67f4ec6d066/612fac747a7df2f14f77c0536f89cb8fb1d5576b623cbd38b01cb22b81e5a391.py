import sympy as sp
import json
C = sp.Matrix([[2,-1,0,0],[-1,2,-1,-1],[0,-1,2,0],[0,-1,0,2]])
B = C.inv()
assert C*B == sp.eye(4)
assert C.det() == 4
# The second column is zero in the discriminant group; columns 1,3,4 are nonzero.
integral_columns = [all(x.is_integer for x in B[:,j]) for j in range(4)]
assert integral_columns == [False, True, False, False]
# These three classes are pairwise distinct, hence exhaust the three nonzero classes.
for i,j in [(0,2),(0,3),(2,3)]:
    assert not all(x.is_integer for x in B[:,i]-B[:,j])
# Compute q_S on all four classes represented by 0 and those three columns.
q_values = []
norms = []
for x in [sp.zeros(4,1), B[:,0], B[:,2], B[:,3]]:
    norm = sp.simplify((x.T*(-C)*x)[0])
    norms.append(str(norm))
    q_values.append(str(sp.simplify(norm % 2)))
assert q_values == ["0", "1", "1", "1"]
result = {"det_C": int(C.det()), "integral_columns": integral_columns,
          "representative_norms": norms, "q_values_mod_2Z": q_values}
print("RESULT: " + json.dumps(result, sort_keys=True))
