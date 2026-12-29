from fractions import Fraction as F
import json

def canonical(v):
    a,b,c,d,e,f=v
    return ([x%4 for x in a],[x%4 for x in b],c%2,d%2,e%8,f%8)

def Q(v):
    a,b,c,d,e,f=canonical(v)
    z = -F(1,2)*sum(x*x for x in a) - F(e*e,8)
    z += -F(5,4)*(b[0]**2+b[1]**2) - F(3,2)*b[2]**2
    z += -F(1,4)*(b[3]**2+b[4]**2)
    z += -F(1,2)*sum(a[i]*b[i] for i in range(5))
    z += -F(1,2)*b[2]*(b[0]+b[1])
    z += -c-F(3,2)*d*d-c*d-F(7,8)*f*f+c*b[0]
    z += F(d,2)*(2*b[0]+2*b[1]+3*b[2])
    z += F(f,2)*(b[0]+b[1]+b[2])
    return z

def add(u,v):
    return canonical(([u[0][i]+v[0][i] for i in range(5)],
                      [u[1][i]+v[1][i] for i in range(5)],
                      u[2]+v[2],u[3]+v[3],u[4]+v[4],u[5]+v[5]))

def vector(J,I):
    a=[0]*5; b=[0]*5
    for j in J:
        if j<=5: a[j-1]+=1
    for k in I:
        a[k-1]+=1; b[k-1]+=2
    S4=[1,2,3,5]; S5=[1,2,3,4]
    return canonical((a,b,int(3 in I),0,2*int(6 in J),4*int(I in (S4,S5))))

S4=[1,2,3,5]; S5=[1,2,3,4]
pairs=[(S4,S4),(S5,S4),(S4,S5),([1,2,3,6],S4)]
a=[vector(J,I) for J,I in pairs]
P=[[Q(add(a[r],a[s]))-Q(a[r])-Q(a[s]) for s in range(4)] for r in range(4)]
expected_P=[[76,69,63,69],[69,68,62,69],[63,62,68,64],[69,69,64,68]]
assert P==expected_P,(P,expected_P)
B=[[F(P[r][s],2)%1 for s in range(4)] for r in range(4)]
expected=[[F(0),F(1,2),F(1,2),F(1,2)],
          [F(1,2),F(0),F(0),F(1,2)],
          [F(1,2),F(0),F(0),F(0)],
          [F(1,2),F(1,2),F(0),F(0)]]
assert B==expected,(B,expected)
assert [Q(v) for v in a]==[-38,-36,-36,-36]
P_int=[[int(x) for x in row] for row in P]
print('coordinates:',a)
print('Q(a_r):',[str(Q(v)) for v in a])
print('P:',P_int)
print('beta:',[[str(x) for x in row] for row in B])
print('RESULT: '+json.dumps({'polar_matrix':P_int,'beta_matrix_matches':True,'Q_values':[-38,-36,-36,-36]},sort_keys=True))