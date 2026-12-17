import json, itertools
G = [[4,6,0,0],
     [6,4,6,4],
     [0,6,4,0],
     [0,4,0,0]]
f = [4,-2,2,-3]
e2 = [0,1,0,0]

def dot(x,y):
    Gy = [sum(G[i][j]*y[j] for j in range(4)) for i in range(4)]
    return sum(x[i]*Gy[i] for i in range(4))

res = {}
# --- read the hypothesis data off the matrix literally ---
res['rows'] = G
res['diagonal'] = [G[i][i] for i in range(4)]
assert res['diagonal'] == [4,4,4,0]           # g_44 = 0 (fourth row is [0,4,0,0])
res['symmetric'] = all(G[i][j]==G[j][i] for i in range(4) for j in range(4))
assert res['symmetric']
res['entry_set'] = sorted({G[i][j] for i in range(4) for j in range(4)})
assert res['entry_set'] == [0,4,6]
res['all_entries_even'] = all(G[i][j] % 2 == 0 for i in range(4) for j in range(4))
assert res['all_entries_even']
# off-diagonal values recorded explicitly
res['g12'] = G[0][1]; res['g13'] = G[0][2]; res['g14'] = G[0][3]
res['g23'] = G[1][2]; res['g24'] = G[1][3]; res['g34'] = G[2][3]
assert (res['g12'],res['g13'],res['g14'],res['g23'],res['g24'],res['g34']) == (6,0,0,6,4,0)

# --- Part 1: parity of x.y on a box (redundant with the bilinearity argument, direct check) ---
bad = 0
for xs in itertools.product(range(-2,3), repeat=4):
    for ys in itertools.product(range(-2,3), repeat=4):
        if dot(list(xs), list(ys)) % 2 != 0: bad += 1
res['box_pairs_total'] = 5**8
res['box_pairs_odd'] = bad
assert bad == 0

# --- Gf and G e_2 ---
res['Gf'] = [sum(G[i][j]*f[j] for j in range(4)) for i in range(4)]
assert res['Gf'] == [4,16,-4,-8]
res['Ge2'] = [sum(G[i][j]*e2[j] for j in range(4)) for i in range(4)]
assert res['Ge2'] == [6,4,6,4]
# e_4 . f uses g_44 = 0 : -8 ; with g_44=4 it would be -20 (documents the inconsistency fixed)
res['e4_dot_f_with_g44_0'] = sum(G[3][j]*f[j] for j in range(4))
assert res['e4_dot_f_with_g44_0'] == -8
Gbad = [row[:] for row in G]; Gbad[3][3] = 4
res['e4_dot_f_with_g44_4'] = sum(Gbad[3][j]*f[j] for j in range(4))
assert res['e4_dot_f_with_g44_4'] == -20

# --- criterion (*) for 2*Lambda + Z e_2 ---
def in_2L_plus_Ze2(v):
    return (v[0] % 2 == 0) and (v[2] % 2 == 0) and (v[3] % 2 == 0)
def in_2L_plus_Ze2_bruteforce(v, rng=range(-6,7)):
    # v in 2*Lambda + Z e_2  <=>  exists a_1..a_4, t with v = 2a + t e_2
    for a in itertools.product(rng, repeat=4):
        w = [2*a[i] for i in range(4)]
        t = v[1] - w[1]
        if v[0]==w[0] and v[2]==w[2] and v[3]==w[3]:
            return True
    return False
mismatch = 0
tested = 0
for m in itertools.product(range(-3,4), repeat=4):
    m = list(m)
    tested += 1
    if in_2L_plus_Ze2(m) != in_2L_plus_Ze2_bruteforce(m): mismatch += 1
res['criterion_tested'] = tested
res['criterion_mismatches'] = mismatch
assert mismatch == 0

# --- witness ---
u = [1,-3,1,0]; v = [1,0,0,0]
res['u'] = u; res['v'] = v
res['u_dot_e2'] = dot(u,e2);  assert res['u_dot_e2'] == 0
res['u_dot_f']  = dot(u,f);   assert res['u_dot_f'] % 16 == 0 and res['u_dot_f'] == -48
res['v_dot_u']  = dot(v,u);   assert res['v_dot_u'] % 4 == 2 and res['v_dot_u'] == -14
res['v_dot_f']  = dot(v,f);   assert res['v_dot_f'] % 16 == 4 and res['v_dot_f'] == 4
res['v_in_2L_plus_Ze2'] = in_2L_plus_Ze2(v);  assert res['v_in_2L_plus_Ze2'] is False
res['v_in_2L_plus_Ze2_bruteforce'] = in_2L_plus_Ze2_bruteforce(v)
assert res['v_in_2L_plus_Ze2_bruteforce'] is False

# --- second witness (cross-check) ---
u2 = [-1,-1,1,1]; v2 = [0,0,-1,0]
assert dot(u2,e2) == 0 and dot(u2,f) == -32 and dot(u2,f) % 16 == 0
assert dot(v2,u2) == 2 and dot(v2,f) == 4
assert in_2L_plus_Ze2(v2) is False
res['u2'] = u2; res['v2'] = v2

print("RESULT: " + json.dumps(res, sort_keys=True))
