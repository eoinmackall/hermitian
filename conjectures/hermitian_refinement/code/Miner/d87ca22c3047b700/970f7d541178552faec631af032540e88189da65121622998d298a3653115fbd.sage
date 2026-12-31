import json
A = matrix(ZZ, [[2,1,1],[1,2,1],[1,1,2]])
B = -A
Asnf = A.smith_form()[0]
Bsnf = B.smith_form()[0]
G = block_diagonal_matrix([B,B] + [-2*matrix.identity(2) for _ in range(5)])
Gsnf = G.smith_form()[0]
result = {'A_snf': [int(x) for x in Asnf.diagonal()], 'B_snf': [int(x) for x in Bsnf.diagonal()], 'full_det': int(G.det()), 'full_snf': [int(x) for x in Gsnf.diagonal()]}
assert result['A_snf'] == [1,1,4]
assert result['B_snf'] == [1,1,4]
assert result['full_det'] == 16384
assert result['full_snf'] == [1]*4 + [2]*10 + [4]*2
print('RESULT: ' + json.dumps(result, sort_keys=True))