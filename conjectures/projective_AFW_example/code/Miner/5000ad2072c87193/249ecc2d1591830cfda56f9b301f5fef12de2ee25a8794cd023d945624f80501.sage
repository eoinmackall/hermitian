import json
from sage.all import *

# Exact integer arithmetic on the lattice Lambda from the statement.
G = matrix(ZZ, 4, 4, [[4,6,0,0],[6,4,6,4],[0,6,4,0],[0,4,0,0]])
f  = vector(ZZ, [4,-2,2,-3])
e1 = vector(ZZ, [1,0,0,0])
e2 = vector(ZZ, [0,1,0,0])
e3 = vector(ZZ, [0,0,1,0])
e4 = vector(ZZ, [0,0,0,1])

res = {}
res['symmetric'] = bool(G == G.transpose())
res['det'] = int(G.det())

# pairings of f with the basis, and the two numbers the proof needs
res['f_dot_e1'] = int(f*G*e1)
res['f_dot_e2'] = int(f*G*e2)
res['f_dot_e3'] = int(f*G*e3)
res['f_dot_e4'] = int(f*G*e4)
res['f_dot_f']  = int(f*G*f)
res['e2_dot_f'] = int(e2*G*f)
res['e2_dot_e2']= int(e2*G*e2)
res['e2_dot_f_mod16'] = int((e2*G*f) % 16)
# expand f.f by bilinearity exactly as written in the proof, to confirm the hand expansion
hand = 4*res['f_dot_e1'] - 2*res['f_dot_e2'] + 2*res['f_dot_e3'] - 3*res['f_dot_e4']
res['f_dot_f_hand_expansion'] = int(hand)

# primitivity of f in the free abelian group Z^4 with basis e_1..e_4
coords = [int(c) for c in f.list()]
res['coords_f'] = coords
res['gcd_coords_f'] = int(gcd(coords))
res['n_ge_2_dividing_all_coords'] = [n for n in range(2, 1001)
                                     if all(c % n == 0 for c in coords)]

# saturation of M = Z e_2 (+) Z f  (cross-check of Miner/5000ad2072c87193/3151f3)
A = matrix(ZZ, 2, 4, [list(e2), list(f)])
minors = sorted(int(A[:, [i,j]].det()) for i in range(4) for j in range(i+1,4))
res['minors_2x2_of_e2_f'] = minors
res['gcd_minors'] = int(gcd([abs(m) for m in minors]))
snf = A.smith_form()[0]
res['smith_diag_M'] = [int(snf[k,k]) for k in range(2)]
res['gram_M'] = [[int(e2*G*e2), int(e2*G*f)],[int(f*G*e2), int(f*G*f)]]
res['gram_det_M'] = int((e2*G*e2)*(f*G*f) - (e2*G*f)**2)
# Q-linear independence of e_2 and f follows from nonsingular Gram matrix
res['e2_f_independent_over_Q'] = bool((e2*G*e2)*(f*G*f) - (e2*G*f)**2 != 0)

# the three conclusions at the lattice level (what transport through phi then gives)
assert res['symmetric'] and res['det'] != 0
assert res['f_dot_f'] == 0 == res['f_dot_f_hand_expansion']
assert res['e2_dot_f'] == 16 and res['e2_dot_f_mod16'] == 0
assert res['e2_dot_e2'] == 4
assert res['gram_M'] == [[4,16],[16,0]]
assert res['gcd_coords_f'] == 1 and res['n_ge_2_dividing_all_coords'] == []
assert res['gcd_minors'] == 1 and res['smith_diag_M'] == [1,1]
assert res['e2_f_independent_over_Q']

# transport model: phi = identity is an isometry L=Lambda -> Lambda; check the three
# conclusions for F=phi^{-1}(f), H=phi^{-1}(e_2), and that no n>=2 divides f in Z^4
F, H = f, e2
assert int(F*G*F) == 0 and int(H*G*F) % 16 == 0
assert all(not (n*vector(ZZ,[1,0,0,0]) == f) for n in range(2,50))

print("RESULT: " + json.dumps(res, sort_keys=True))
