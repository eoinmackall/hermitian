import json
G = matrix(ZZ, [[0,4,0,0,0,0],[4,-4,0,0,0,0],[0,0,-4,0,0,-2],[0,0,0,-4,0,-2],[0,0,0,0,4,2],[0,0,-2,-2,2,0]])
D = matrix(ZZ, [[2,0,0,0,0,0],[0,2,0,0,0,0],[0,0,4,0,0,0],[0,0,0,4,0,0],[0,0,0,0,4,0],[0,0,0,0,0,4]])
P = matrix(ZZ, [[1,0,0,0,0,1],[0,1,0,0,1,0],[0,1,-1,0,1,0],[0,0,-1,1,0,0],[0,0,-1,0,1,0],[-1,0,0,0,0,0]])
Q = matrix(ZZ, [[0,0,1,0,-1,-1],[0,0,0,0,0,-1],[-1,1,-2,1,1,-2],[-1,1,-2,0,1,-2],[-1,2,-4,1,2,-2],[2,-3,6,-2,-2,4]])
assert P*G*Q == D
assert abs(int(P.det())) == 1
assert abs(int(Q.det())) == 1
assert int(G.det()) == -1024
assert [int(D[i,i]) for i in range(6)] == [2,2,4,4,4,4]
assert all(D[i,i] > 0 and D[i+1,i+1] % D[i,i] == 0 for i in range(5))
assert abs(int(G.det())) == 2**2 * 4**4
result = {'det_G': int(G.det()), 'det_P': int(P.det()), 'det_Q': int(Q.det()), 'PGQ_equals_D': bool(P*G*Q == D), 'snf_diag': [int(D[i,i]) for i in range(6)], 'quotient_order': int(2**2 * 4**4)}
print('RESULT: ' + json.dumps(result, sort_keys=True))