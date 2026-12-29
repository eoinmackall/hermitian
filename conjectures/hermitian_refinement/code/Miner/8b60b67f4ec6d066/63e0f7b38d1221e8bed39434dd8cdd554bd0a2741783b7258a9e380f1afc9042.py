from fractions import Fraction as F
import json

# Exact finite computation in the displayed coordinates.
# A coordinate vector is (a_1,...,a_5,b_1,...,b_5,c,d,e,f).
def canonical(v):
    return tuple([x % 4 for x in v[:10]] + [v[10] % 2, v[11] % 2, v[12] % 8, v[13] % 8])
def group_add(x,y):
    return canonical(tuple(a+b for a,b in zip(x,y)))
def Q(v):
    a=v[:5]; b=v[5:10]; c,d,e,f=v[10:]
    return (-F(1,2)*sum(t*t for t in a) - F(e*e,8)
            - F(5,4)*(b[0]**2+b[1]**2) - F(3,2)*b[2]**2
            - F(1,4)*(b[3]**2+b[4]**2)
            - F(1,2)*sum(a[i]*b[i] for i in range(5))
            - F(1,2)*b[2]*(b[0]+b[1]) - c - F(3,2)*d*d - c*d
            - F(7,8)*f*f + c*b[0]
            + F(d,2)*(2*b[0]+2*b[1]+3*b[2])
            + F(f,2)*(b[0]+b[1]+b[2]))
S4={1,2,3,5}; S5={1,2,3,4}
pairs=[(S4,S4),(S5,S4),(S4,S5),({1,4,5,6},S4)]
def element(J,I):
    a=[0]*5; b=[0]*5; c=d=e=f=0
    for j in J:
        if j <= 5: a[j-1] += 1
        else:
            assert j == 6
            e += 2
    for k in I:
        a[k-1] += 1
        b[k-1] += 2
    if I in (S4,S5): f += 4
    if 3 in I: c += 1
    return canonical(tuple(a+b+[c,d,e,f]))
A=[element(J,I) for J,I in pairs]
expected_A=[
 (2,2,2,0,2,2,2,2,0,2,1,0,0,4),
 (2,2,2,1,1,2,2,2,0,2,1,0,0,4),
 (2,2,2,1,1,2,2,2,2,0,1,0,0,4),
 (2,1,1,1,2,2,2,2,0,2,1,0,2,4)]
assert A == expected_A
qvals=[Q(x) for x in A]
assert qvals == [F(-38),F(-36),F(-36),F(-34)]
sumQ=[]; P=[]
for i in range(4):
    qr=[]; pr=[]
    for j in range(4):
        z=group_add(A[i],A[j])
        qz=Q(z)
        p=qz-qvals[i]-qvals[j]
        qr.append(qz); pr.append(p)
    sumQ.append(qr); P.append(pr)
expected_sumQ=[[0,-5,-11,-10],[-5,-4,-10,-16],[-11,-10,-4,-23],[-10,-16,-23,-8]]
expected_P=[[76,69,63,62],[69,68,62,54],[63,62,68,47],[62,54,47,60]]
assert sumQ == expected_sumQ, sumQ
assert P == expected_P, P
beta=[]
for row in P:
    br=[]
    for p in row:
        b=F(p,2)
        br.append(b-F(b.numerator//b.denominator))
    beta.append(br)
expected_beta=[[F(0),F(1,2),F(1,2),F(0)],
               [F(1,2),F(0),F(0),F(0)],
               [F(1,2),F(0),F(0),F(1,2)],
               [F(0),F(0),F(1,2),F(0)]]
assert beta == expected_beta, beta
result={'ok':True,
        'A':[list(x) for x in A],
        'Q(a_r)':[str(x) for x in qvals],
        'Q(a_r+a_s)':[[str(x) for x in row] for row in sumQ],
        'P':[[str(x) for x in row] for row in P],
        'beta':[[str(x) for x in row] for row in beta]}
print('RESULT: '+json.dumps(result,sort_keys=True))