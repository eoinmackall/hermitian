from fractions import Fraction as F
import json

K={1:{1,2},2:{3,4},3:{2,4,5},4:set(),5:set()}
L={1:{1,3,5,7},2:{1,2,5,6},3:{1,2,3,4},4:set(),5:set()}
S4={1,2,3,5}; S5={1,2,3,4}

def vec(s=None,z=None,w=None,u=None):
    return (list(s or [F(0)]*6),list(z or [F(0)]*6),list(w or [F(0)]*8),list(u or [F(0)]*5))
def add(*xs):
    return tuple([sum(x[c][d] for x in xs) for d in range(len(xs[0][c]))] for c in range(4))
def scale(factor,x):
    return tuple([factor*v for v in component] for component in x)
def omega(ell):
    w=[F(-1,8)]*8; w[ell-1]=F(7,8); return w

def generator(kind,i=1):
    if kind=='h':
        s=[F(0)]*6; s[i-1]=F(1,2); return vec(s=s)
    if kind=='gamma':
        s=[F(0)]*6; s[5]=F(1,4); return vec(s=s)
    if kind=='delta1':
        z=[F(0)]*6; z[0]=F(1); return vec(z=z)
    if kind=='alpha':
        return vec(w=omega(1))
    if kind=='xi':
        s=[F(0)]*6; s[i-1]=F(1,4)
        z=[F(0)]*6
        for k in K[i]: z[k-1]-=F(1,2)
        w=[F(0)]*8
        for ell in L[i]:
            w=[w[j]-omega(ell)[j]/2 for j in range(8)]
        u=[F(0)]*5; u[i-1]=F(-1,4)
        return vec(s=s,z=z,w=w,u=u)
    raise ValueError(kind)

def a_vector(J,I):
    terms=[generator('h',j) for j in sorted(J)]
    terms += [add(generator('h',k),scale(F(2),generator('xi',k))) for k in sorted(I)]
    if I in (S4,S5): terms += [scale(F(4),generator('alpha'))]
    if 3 in I: terms += [generator('delta1')]
    return add(*terms)

def bilinear(x,y):
    return (-2*sum(a*b for a,b in zip(x[0],y[0]))
            -sum(a*b for a,b in zip(x[1],y[1]))
            -sum(a*b for a,b in zip(x[2],y[2]))
            -2*sum(a*b for a,b in zip(x[3],y[3])))

# A basis of T in the four-component embedding (S,D6,A7,u).
def t_basis():
    out=[]
    for i in range(5):
        z=[F(0)]*6; z[i]=F(1); z[5]=F(-1); out.append(vec(z=z))
    z=[F(0)]*6; z[5]=F(2); out.append(vec(z=z))
    for i in range(7):
        w=[F(0)]*8; w[i]=F(1); w[7]=F(-1); out.append(vec(w=w))
    for i in range(5):
        u=[F(0)]*5; u[i]=F(1); out.append(vec(u=u))
    assert len(out)==18
    return out

def f_lift(t):
    z,w,u=t[1],t[2],t[3]
    F1=z[0]+z[1]+w[1]+w[3]+w[5]+w[7]+u[0]
    F2=z[2]+z[3]+w[2]+w[3]+w[6]+w[7]+u[1]
    F3=z[1]+z[3]+z[4]+w[4]+w[5]+w[6]+w[7]+u[2]
    return [F1,F2,F3,u[3],u[4],F(0)]

# (2S,0), together with a graph section over a basis of T, is a Z-basis of N_f.
n_basis=[add(vec(s=[F(2) if d==i else F(0) for d in range(6)])) for i in range(6)]
for t in t_basis(): n_basis.append(add(vec(s=f_lift(t)),t))
assert len(n_basis)==24
# Check that this really is an even integral lattice basis candidate: all pairings are integral and norms even.
for n in n_basis:
    assert bilinear(n,n).denominator==1 and int(bilinear(n,n))%2==0
    for m in n_basis: assert bilinear(n,m).denominator==1

cases=[('S4,S4',S4,S4,-38),('S5,S4',S5,S4,-36),('S4,S5',S4,S5,-36)]
report=[]
for name,J,I,q_expected in cases:
    x=a_vector(J,I)
    # Exact finite dual check against the basis of N_f.
    assert all(bilinear(x,n).denominator==1 for n in n_basis)
    q=bilinear(x,x)
    assert q==q_expected and q%2==0
    report.append({'case':name,'S':[str(v) for v in x[0]],'D':[str(v) for v in x[1]],'A':[str(v) for v in x[2]],'u':[str(v) for v in x[3]],'q':str(q),'q_mod_2Z':str(q%2),'dual_checks':24})
print(json.dumps({'cases':report,'n_basis_size':len(n_basis)},sort_keys=True))
print('RESULT: '+json.dumps({'ok':True,'cases':report},sort_keys=True))