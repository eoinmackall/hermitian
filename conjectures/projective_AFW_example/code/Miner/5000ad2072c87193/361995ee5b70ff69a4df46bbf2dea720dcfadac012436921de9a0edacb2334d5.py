import json

G = [[4,6,0,0],[6,4,6,4],[0,6,4,0],[0,4,0,0]]
def ip(a,b):
    t=[sum(G[i][j]*b[j] for j in range(4)) for i in range(4)]
    return sum(a[i]*t[i] for i in range(4))

co={'f':(4,-2,2,-3),'x':(-3,2,-1,2),'v':(1,0,0,0),'u':(5,1,1,0)}

# --- hypothesis consistency of the numeric data (all exact integers) ---
assert all(G[i][j]==G[j][i] for i in range(4) for j in range(4)), "Gram not symmetric"
assert ip(co['v'],co['u'])%4==2
assert ip(co['u'],co['f'])%32==0
assert ip(co['u'],co['x'])%32==0
vV = ip(co['v'],co['v']); vX = ip(co['v'],co['x'])
assert vV==4 and vX==0, (vV,vX)

# --- cohomology ring of S x E in degrees 2 -> 4 (exact integer arithmetic) ---
# deg-2 class  (alpha_vec, k) := alpha + k*eta_E
# deg-4 class  (n, vec)       := n*eta_Y + (alpha)eta_E  where alpha has coordinates vec
# uses: eta_E^2 = 0 (H^4(E,Z)=0), alpha*beta = (alpha.beta)eta_Y, alpha*(k eta_E)=(k alpha)eta_E
def cup2(p,q):
    (a,ka),(b,kb)=p,q
    return (ip(a,b), tuple(ka*b[j]+kb*a[j] for j in range(4)))
def smul(c,P): return (c*P[0], tuple(c*p for p in P[1]))
def add4(P,Q): return (P[0]+Q[0], tuple(P[1][i]+Q[1][i] for i in range(4)))

qb=(co['v'],-4)      # q^* b
qM=(co['x'], 8)      # q^* c1(M)

P = add4(cup2(qb,qb), cup2(qb,qM))               # q^*(b^2 + b c1(M))
expected = (4, tuple(-4*co['x'][i] for i in range(4)))   # 4 eta_Y - 4 x eta_E
assert P==expected, (P,expected)
# hence b^2 + b c1(M) is integral, of type (2,2) (its pullback is algebraic), and
# with c=c1(M), d=-(b^2+b c1(M)) we get b^2+bc+d = 0 in 2 H^4(X,Z):
assert all(t%2==0 for t in [P[0]]+list(P[1]))

# --- consistency with the paper's description  q^*H^{1,1}(X,Z) = {x + n eta_E : n = -x.f mod 16} ---
assert ip(co['x'],co['f'])%16 == (-8)%16, ip(co['x'],co['f'])

# --- the necessary condition (rank 4) also holds: (3b^2+3b c1(M)+c1(M)^2)/2 is integral (2,2) ---
b2,bmu,m2 = cup2(qb,qb), cup2(qb,qM), cup2(qM,qM)
T = add4(add4(smul(3,b2),smul(3,bmu)),m2)
assert all(t%2==0 for t in [T[0]]+list(T[1])), T
half=(T[0]//2, tuple(t//2 for t in T[1]))
assert half==(2, tuple(2*co['x'][i] for i in range(4))), half   # = 2 eta_Y + 2 x eta_E

# --- parity test against w, as in the paper's obstruction (here it vanishes) ---
# int_X (b^2 + b c1(M) + d) w  = (1/16)*int_{SxE}(q^*(...) * u)
int_b2u  = (ip(co['v'],co['v'])*0 - 8*ip(co['u'],co['v']))//16          # (-8 u.v)/16
int_bmub = ( 8*ip(co['v'],co['u']) - 4*ip(co['x'],co['u']))//16
assert -8*ip(co['u'],co['v']) % 16 == 0 and (8*ip(co['v'],co['u'])-4*ip(co['x'],co['u']))%16==0
assert int_b2u + int_bmub == 0, (int_b2u,int_bmub)
# and for any d in H^{2,2}(X,Z) with q^*d = s eta_Y + t eta_E, t in Z f + Z x:  (t.u)/16 even
for (a,bb) in [(1,0),(0,1),(3,-2),(-5,7)]:
    tvec=tuple(a*co['f'][i]+bb*co['x'][i] for i in range(4))
    assert ip(tvec,co['u'])%32==0

out={'v_v':vV,'v_x':vX,'v_u':ip(co['v'],co['u']),'u_f':ip(co['u'],co['f']),'u_x':ip(co['u'],co['x']),
     'x_x':ip(co['x'],co['x']),'f_f':ip(co['f'],co['f']),'f_x':ip(co['f'],co['x']),'u_u':ip(co['u'],co['u']),
     'qstar_b2_plus_b_c1M':['4 eta_Y', list(P[1])], 'equals_4etaY_minus_4xetaE':True,
     'half_of_3b2_3bmu_mu2':[str(half[0])+' eta_Y', list(half[1])],
     'int_X_b2_w':int_b2u,'int_X_b_c1M_w':int_bmub,'x_f':ip(co['x'],co['f'])}
print("RESULT: "+json.dumps(out,sort_keys=True))
