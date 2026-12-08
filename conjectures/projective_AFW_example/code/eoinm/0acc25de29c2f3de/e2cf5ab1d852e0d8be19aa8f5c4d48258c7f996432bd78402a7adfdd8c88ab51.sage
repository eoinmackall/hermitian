
from sage.all import *
import json, random

# ===== Part 1: symbolic identities over Z, using 2s = a+c =====
R = PolynomialRing(ZZ, names=('a','b','c','d','u','s'))
a,b,c,d,u,s = R.gens()
G = matrix(R, [[4,6,0,0],[6,4,6,4],[0,6,4,0],[0,4,0,0]])
def dot(x,y): return sum(x[i]*G[i][j]*y[j] for i in range(4) for j in range(4))
H = vector(R,[a,b,c,d]); v = vector(R,[1,0,0,0]); f = vector(R,[4,-2,2,-3])
z = vector(R,[u,1,u,0])
Q = a^2+3*a*b+b^2+3*b*c+2*b*d+c^2
id1 = R(dot(H,H) - 4*Q)                          # H.H = 4Q
id2 = R(dot(H,f) - 4*(a+4*b-c-2*d))               # H.f = 4(a+4b-c-2d)
id3 = R(dot(v,z) - (4*u+6))                        # v.z = 4u+6
id4 = R(dot(z,f) - 16)                             # z.f = 16
Hz = R(dot(H,z)); E = 2*u*s + 3*u*b + 3*s + b + d
id5 = (Hz - 4*E).subs({s:(a+c)/2}) * 2             # H.z = 4E with 2s = a+c
ids=[id1,id2,id3,id4,id5]
print("symbolic identities (all must be 0):", ids)
assert all(t==0 for t in ids)

# ===== Part 2: all residue classes mod 4 obeying the hypotheses =====
GZ = [[4,6,0,0],[6,4,6,4],[0,6,4,0],[0,4,0,0]]
def dotZ(x,y): return sum(x[i]*GZ[i][j]*y[j] for i in range(4) for j in range(4))
fZ=(4,-2,2,-3); vZ=(1,0,0,0)
def QZ(t):
    a0,b0,c0,d0=t; return a0*a0+3*a0*b0+b0*b0+3*b0*c0+2*b0*d0+c0*c0
hyp=0; bad=[]; b_even=0
for A0 in range(4):
 for B0 in range(4):
  for C0 in range(4):
   for D0 in range(4):
    if (A0+4*B0-C0-2*D0) % 4: continue            # 16 | H.f
    if QZ((A0,B0,C0,D0)) % 2 != 1: continue       # H.H=4 => Q(H)=1 odd
    hyp += 1
    if B0 % 2 == 0: b_even += 1
    ss=((A0+C0)//2) % 2; uu=(ss+D0+1) % 2
    zz=(uu,1,uu,0)
    if not (dotZ(vZ,zz)%4==2 and dotZ((A0,B0,C0,D0),zz)%8==0
            and dotZ(zz,fZ)%8==0 and dotZ(zz,fZ)%16==0):
        bad.append((A0,B0,C0,D0,zz))
print("classes mod 4 meeting hypotheses:", hyp, "| with b even:", b_even, "| failures:", len(bad))
assert hyp>0 and b_even==0 and len(bad)==0

# ===== Part 3: end to end on every H with |ordinates| <= N meeting the hypotheses =====
N=30; cnt=0; ex=[]
for a0 in range(-N,N+1):
 for b0 in range(-N,N+1):
  for c0 in range(-N,N+1):
   Rr = 1-(a0*a0+3*a0*b0+b0*b0+3*b0*c0+c0*c0)     # from 2*b*d = Rr
   cands=[]
   if b0!=0:
     if Rr % (2*b0)==0: cands=[Rr//(2*b0)]
   else:
     if Rr==0: cands=list(range(-N,N+1))
   for d0 in cands:
    if abs(d0)>N: continue
    Ht=(a0,b0,c0,d0)
    if QZ(Ht)!=1 or dotZ(Ht,fZ)%16!=0: continue
    assert dotZ(Ht,Ht)==4
    ss=(a0+c0)//2; uu=(ss+d0+1)%2
    ww=(uu,1,uu,0); zz=ww; kk=1; ll=0
    assert kk%2==1 and ll%8==0
    assert dotZ(vZ,ww)%4==2 and dotZ(Ht,ww)%8==0
    assert dotZ(vZ,zz)%4==2 and dotZ(Ht,zz)%8==0
    assert dotZ(zz,fZ)%8==0
    assert (kk*dotZ(zz,fZ)+2*ll*dotZ(vZ,zz))%16==0
    cnt+=1
    if len(ex)<3: ex.append([list(Ht),list(zz)])
print("exhaustive box count:", cnt)

# ===== Part 4: random huge H meeting the hypotheses (no bound on size) =====
rnd=random.Random("eoinm-seed-2024")   # fixed, seedable python str
cnt2=int(0); tries=int(0)
Bs=[1,-1,3,-3,5,-5,17,-17,101,-101,1001,-1001]
while cnt2<2000 and tries<1000000:
    tries+=1
    b0=rnd.choice(Bs); a0=ZZ(rnd.randint(-10**15,10**15)); c0=ZZ(rnd.randint(-10**15,10**15))
    b0=ZZ(b0)
    Rr=1-(a0*a0+3*a0*b0+b0*b0+3*b0*c0+c0*c0)
    if Rr % (2*b0): continue
    d0=Rr//(2*b0); Ht=(a0,b0,c0,d0)
    if QZ(Ht)!=1 or dotZ(Ht,fZ)%16!=0: continue
    ss=(a0+c0)//2; uu=(ss+d0+1)%2; zz=(uu,1,uu,0); ww=zz
    assert dotZ(vZ,ww)%4==2 and dotZ(Ht,ww)%8==0
    assert dotZ(vZ,zz)%4==2 and dotZ(Ht,zz)%8==0
    assert dotZ(zz,fZ)%8==0 and dotZ(zz,fZ)%16==0
    cnt2+=1
print("random huge:", cnt2, "tries:", tries)
print("RESULT: "+json.dumps({"symbolic_identities_all_zero":True,"classes_mod4":int(hyp),
                             "classes_with_b_even":int(b_even),"classes_failing":int(len(bad)),
                             "box":int(cnt),"random_huge":int(cnt2),"tries":int(tries),
                             "examples":[[[int(t) for t in Hh],[int(t) for t in Zz]] for Hh,Zz in ex]}))
