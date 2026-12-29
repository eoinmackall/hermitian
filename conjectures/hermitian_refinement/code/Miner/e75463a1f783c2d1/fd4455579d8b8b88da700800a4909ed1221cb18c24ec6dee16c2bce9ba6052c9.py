import itertools, json
# q(a,b,c) = -(4ab+c^2)/8 mod 2Z, with a,b mod 4 and c mod 8.
# Its value is k/8 mod 2Z precisely when -4ab-c^2 == k (mod 16).
N=[0]*16
examples=[None]*16
for a,b,c in itertools.product(range(4),range(4),range(8)):
    k=(-4*a*b-c*c)%16
    N[k]+=1
    if examples[k] is None:
        examples[k]=(a,b,c)
expected=[20, 0, 0, 8, 12, 0, 0, 24, 12, 0, 0, 8, 20, 0, 0, 24]
assert sum(N)==128
assert N==expected
zero_count=sum(n*n for n in N)
assert zero_count==2368
# Independently enumerate all 16384 pairs in A_0.
brute=0
for a,b,c,ap,bp,cp in itertools.product(range(4),range(4),range(8),range(4),range(4),range(8)):
    if (-4*a*b-c*c+4*ap*bp+cp*cp)%16==0:
        brute+=1
assert brute==zero_count==2368
print('N[k], k=0,...,15:',N)
print('sum N^2 =',zero_count,'brute =',brute)
print('examples:',examples)
print('RESULT: '+json.dumps({'N':N,'zero_count':zero_count,'brute':brute,'total':16384}))
