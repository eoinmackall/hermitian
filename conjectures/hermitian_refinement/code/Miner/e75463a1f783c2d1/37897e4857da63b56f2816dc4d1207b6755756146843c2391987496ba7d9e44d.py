from fractions import Fraction
from itertools import product
import json

# Coordinates: D1,D2,H1..H5,X1..X5,C,C'.
mods = [2,2] + [4]*10 + [8,8]
n = len(mods)
zero = (0,)*n

def add(x,y):
    return tuple((a+b)%m for a,b,m in zip(x,y,mods))

def neg(x):
    return tuple((-a)%m for a,m in zip(x,mods))

def mul(k,x):
    return tuple((k*a)%m for a,m in zip(x,mods))

def closure(gens):
    gens = set(gens)
    out = {zero}
    changed = True
    while changed:
        changed = False
        for x in list(out):
            for g in gens:
                y = add(x,g)
                if y not in out:
                    out.add(y); changed = True
    return out

def vec(**kw):
    x=[0]*n
    for k,v in kw.items():
        if k.startswith('D'): i=int(k[1:])-1
        elif k[0]=='H': i=2+int(k[1:])-1
        elif k[0]=='X': i=7+int(k[1:])-1
        elif k=='C': i=12
        elif k=='Cp': i=13
        else: raise ValueError(k)
        x[i]=v
    return tuple(x)

def Q(x):
    c,d=x[0],x[1]
    aa=x[2:7]
    bb=x[7:12]
    e,f=x[12],x[13]
    val = -Fraction(1,2)*sum(a*a for a in aa)
    val -= Fraction(e*e,8)
    val -= Fraction(5,4)*(bb[0]**2+bb[1]**2)
    val -= Fraction(3,2)*bb[2]**2
    val -= Fraction(1,4)*(bb[3]**2+bb[4]**2)
    val -= Fraction(1,2)*sum(a*b for a,b in zip(aa,bb))
    val -= Fraction(1,2)*bb[2]*(bb[0]+bb[1])
    val -= c
    val -= Fraction(3,2)*d*d
    val -= c*d
    val -= Fraction(7,8)*f*f
    val += c*bb[0]
    val += Fraction(d,2)*(2*bb[0]+2*bb[1]+3*bb[2])
    val += Fraction(f,2)*(bb[0]+bb[1]+bb[2])
    return val

def in2Z(x):
    return (x/2).denominator == 1

def beta(x,y):
    return Q(add(x,y))-Q(x)-Q(y)

# U and E.
Ugens=[vec(H1=2),vec(H2=2),vec(H3=2),vec(H4=2),vec(H5=2),vec(C=4)]
Egens=[add(vec(H1=2),vec(Hi=2)) for Hi in []] # placeholder unused
Egens=[add(vec(H1=2),vec(**{f'H{i}':2})) for i in range(2,6)]
U=closure(Ugens)
E=closure(Egens)
assert len(U)==64 and len(E)==16 and E <= U

# The five a_c.
a=[]
for c in range(1,6):
    x=zero
    for j in range(1,6):
        if j!=c:
            x=add(x,vec(**{f'H{j}':2}))
            x=add(x,vec(**{f'X{j}':2}))
    if c in (4,5): x=add(x,vec(Cp=4))
    if c!=3: x=add(x,vec(D1=1))
    a.append(x)
assert len(set(a))==5
assert all(mul(2,x)==zero for x in a)
s=zero
for x in a: s=add(s,x)
assert s==zero
A0=closure(a)
assert len(A0)==16
H0=closure(list(E)+a)
assert len(H0)==256
assert H0 & U == E

# Reduction A -> A/U.
qmods=[2,2]+[2]*5+[4]*5+[4,8]
def qred(x):
    return (x[0]%2,x[1]%2,
            *(v%2 for v in x[2:7]),
            *(v%4 for v in x[7:12]),
            x[12]%4,x[13]%8)
def qadd(x,y):
    return tuple((a+b)%m for a,b,m in zip(x,y,qmods))
def qzero(): return (0,)*len(qmods)
def qclosure(gens):
    out={qzero()}; changed=True
    while changed:
        changed=False
        for x in list(out):
            for g in gens:
                y=qadd(x,g)
                if y not in out: out.add(y); changed=True
    return out
D=qclosure([qred(x) for x in a])
assert len(D)==16
assert {qred(x) for x in H0}==D

# Isotropy of the base subgroup and beta(H0,U)=0.
assert all(in2Z(Q(x)) for x in H0)
assert all(in2Z(Q(u)) for u in U)
assert all(in2Z(beta(h,u)) for h in H0 for u in U)

# Cosets of E in U, with canonical representatives.
def coset(u):
    return frozenset(add(u,e) for e in E)
cosets={coset(u) for u in U}
assert len(cosets)==4
reps=sorted(next(iter(cc)) for cc in cosets)
assert len(set(reps))==4

# Every subgroup with projection D and intersection E is one of these
# graph sections. Enumerate all 4^4 choices and check all claims directly.
candidates=set()
section_count=0
for choices in product(reps, repeat=4):
    section_count += 1
    gens=list(E)+[add(a[i],choices[i]) for i in range(4)]
    H=closure(gens)
    assert len(H)==256
    assert H & U == E
    assert {qred(x) for x in H}==D
    assert all(in2Z(Q(x)) for x in H)
    candidates.add(frozenset(H))
assert section_count==256
assert len(candidates)==256

# Check the fifth lift relation used in the proof.
assert add(add(add(a[0],a[1]),a[2]),a[3])==a[4]

result={
 '|U|':len(U),'|E|':len(E),'|D|':len(D),'|H0|':len(H0),
 'sections_enumerated':section_count,'distinct_isotropic_subgroups':len(candidates),
 'base_Q_vanishes':True,'beta_H0_U_vanishes':True,
 'all_sections_Q_vanish':True
}
print('RESULT: '+json.dumps(result,sort_keys=True))