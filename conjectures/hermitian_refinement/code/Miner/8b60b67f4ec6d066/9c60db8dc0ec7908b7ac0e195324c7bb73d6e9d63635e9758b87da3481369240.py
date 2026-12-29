import itertools, json
N=8
vectors=list(itertools.product(range(N), repeat=2))
def mv(M,v):
    a,b,c,d=M
    return ((a*v[0]+b*v[1])%N,(c*v[0]+d*v[1])%N)
def S(v):
    return v[0]*v[0]+v[1]*v[1]
def det(M):
    a,b,c,d=M
    return a*d-b*c
def preserves(M):
    # q(Mv)-q(v) in 2Z exactly when S(Mv)-S(v) is divisible by 16.
    return all((S(mv(M,v))-S(v))%16==0 for v in vectors)
all_matrices=list(itertools.product(range(N), repeat=4))
autos=[M for M in all_matrices if det(M)%2==1 and preserves(M)]
claimed=[]
for eps in (1,-1):
    for delta in (1,-1):
        claimed.extend([
            (eps%N,0,0,delta%N),
            (0,eps%N,delta%N,0),
            (eps%N,4,4,delta%N),
            (4,eps%N,delta%N,4),
        ])
assert len(claimed)==16
assert len(set(claimed))==16
assert len(autos)==16
assert set(autos)==set(claimed)
# Check that every listed matrix is invertible, with an explicit adjugate inverse modulo 8.
def mm(A,B):
    a,b,c,d=A; e,f,g,h=B
    return ((a*e+b*g)%N,(a*f+b*h)%N,(c*e+d*g)%N,(c*f+d*h)%N)
I=(1,0,0,1)
for M in claimed:
    a,b,c,d=M
    di=pow(det(M),-1,N)
    inv=(d*di%N,(-b)*di%N,(-c)*di%N,a*di%N)
    assert mm(M,inv)==I and mm(inv,M)==I
print('q-preserving automorphism matrices (row-major residues modulo 8):')
for M in sorted(autos): print(M)
print('RESULT: '+json.dumps({'count':len(autos),'claimed_count':len(claimed),'sets_equal':set(autos)==set(claimed),'sorted_automorphisms':sorted(autos)},sort_keys=True))