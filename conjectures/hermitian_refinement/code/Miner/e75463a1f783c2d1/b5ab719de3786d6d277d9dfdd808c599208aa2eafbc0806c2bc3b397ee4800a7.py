import json
A = [
[0,0,0,0,1,0],
[1,1,0,0,0,1],
[1,0,1,1,0,1],
[0,1,1,1,0,1],
[1,1,1,0,0,0],
[1,1,0,1,0,0],
]
B_C = [
[0,1,0,0,0,0],
[1,0,0,0,0,0],
[0,0,0,1,0,0],
[0,0,1,0,0,0],
[0,0,0,0,1,0],
[0,0,0,0,0,1],
]
B_R = [
[1,0,0,0,0,0],
[0,1,0,0,0,0],
[0,0,1,0,0,0],
[0,0,0,1,0,0],
[0,0,0,0,0,1],
[0,0,0,0,1,0],
]
def mm(X,Y):
    return [[sum(X[i][k]*Y[k][j] for k in range(len(Y)))%2 for j in range(len(Y[0]))] for i in range(len(X))]
def tr(X): return [list(x) for x in zip(*X)]
pullback = mm(mm(A,B_C),tr(A))
assert pullback == B_R, (pullback,B_R)
# Determinant over F2, via elimination.
M = [row[:] for row in A]
rank = 0
for col in range(6):
    p = next((r for r in range(rank,6) if M[r][col]), None)
    assert p is not None
    M[rank],M[p] = M[p],M[rank]
    for r in range(6):
        if r != rank and M[r][col]:
            M[r] = [(x^y) for x,y in zip(M[r],M[rank])]
    rank += 1
assert rank == 6
# Check all 64 vectors directly using Q=2q mod 4.
def add(a,b): return tuple(x^y for x,y in zip(a,b))
def qc(x):
    u,v,up,vp,s,t=x
    return (2*u*v+2*up*vp+t-s)%4
def qd(x): return (-sum(x))%4
def qe(x):
    e,d=x
    return (2*(e+d+e*d))%4
images = [tuple(row) for row in A]
for mask in range(64):
    d = tuple((mask>>i)&1 for i in range(4))
    e = ((mask>>4)&1,(mask>>5)&1)
    z = (0,0,0,0,0,0)
    for i in range(6):
        if (mask>>i)&1:
            z = add(z,images[i])
    qr = (qd(d)+qe(e))%4
    assert qc(z) == qr, (mask,z,qc(z),qr)
print(json.dumps({'pullback':pullback,'rank':rank,'all_64_checked':True,'basis_images':images},sort_keys=True))
print('RESULT: ' + json.dumps({'ok':True,'pullback':pullback,'rank':rank},sort_keys=True))