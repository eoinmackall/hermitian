B = Matrix(QQ, [[0,4,0,0,0,0],[4,-4,0,0,0,0],[0,0,-4,0,0,0],[0,0,0,-4,0,0],[0,0,0,0,4,0],[0,0,0,0,0,4]])
assert B.det() == -4096
assert 4*B.inverse() == Matrix(ZZ, [[1,1,0,0,0,0],[1,0,0,0,0,0],[0,0,-1,0,0,0],[0,0,0,-1,0,0],[0,0,0,0,1,0],[0,0,0,0,0,1]])
y = vector(QQ, [QQ(1)/2,0,QQ(1)/2,QQ(1)/2,QQ(1)/2,QQ(1)/2])
z = B*y
assert list(z) == [0,2,-2,-2,2,2]
# q in sixth coordinate g
a,b,c,d,e,g = [QQ(0),QQ(2),QQ(2),QQ(2),QQ(2),QQ(2)]
q = a*a/4 + a*b/2 - c*c/4 - d*d/4 + e*e/4 + g*g/4
assert q == 0
# Check the discriminant quadratic polynomial against z^T B^-1 z for all f^6 residues would be 4096, done exactly.
for coords in __import__('itertools').product(range(4), repeat=6):
    zz = vector(QQ, coords)
    val = zz * B.inverse() * zz
    aa,bb,cc,dd,ee,gg = coords
    expected = QQ(aa*aa)/4 + QQ(aa*bb)/2 - QQ(cc*cc)/4 - QQ(dd*dd)/4 + QQ(ee*ee)/4 + QQ(gg*gg)/4
    # equality modulo 2Z
    assert (val-expected).denominator() == 1 and (val-expected).numerator() % 2 == 0
print('All exact checks passed for all 4096 residue representatives.')
print('RESULT: "ok"')