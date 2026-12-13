import json

def run(r):
    names = []
    for i in range(r):
        for j in range(i, r):
            names.append('g%d%d' % (i+1, j+1))
    for i in range(r):
        for j in range(r):
            names.append('a%d%d' % (i+1, j+1))
    for i in range(r):
        names.append('x%d' % (i+1))
    for i in range(r):
        names.append('y%d' % (i+1))
    R = PolynomialRing(QQ, names)
    d = dict((n, R.gen(k)) for k, n in enumerate(names))
    G = matrix(R, r, r, lambda i,j: d['g%d%d'%(min(i,j)+1,max(i,j)+1)])
    A = matrix(R, r, r, lambda i,j: d['a%d%d'%(i+1,j+1)])
    x = matrix(R, r, 1, [d['x%d'%(i+1)] for i in range(r)])
    y = matrix(R, r, 1, [d['y%d'%(i+1)] for i in range(r)])
    assert G == G.transpose()
    K = FractionField(R)          # localizing Z[g,a,x,y] away from det G = 0
    G = G.change_ring(K); A = A.change_ring(K)
    x = x.change_ring(K); y = y.change_ring(K)
    Gi = G.inverse()
    I = matrix(K, r, r, lambda i,j: K(1) if i==j else K(0))
    assert Gi*G == I and G*Gi == I
    assert all(v.denominator() == 1 for v in (G.det()*Gi).list())   # det(G)*G^{-1} = adj(G) integral
    tau = lambda M: Gi * M.transpose() * G
    assert G*tau(A) == A.transpose()*G              # (1)
    assert tau(tau(A)) == A                         # (2)  tau^2 = id
    alpha = lambda u,v: u*v.transpose()*G           # (3)
    X = alpha(x,y)
    assert alpha(tau(A)*x, y) == tau(A)*X           # (4)
    assert alpha(x, A*y) == X*tau(A)                # (5)
    assert alpha(tau(A)*x, y) - alpha(x, A*y) == tau(A)*X - X*tau(A)    # (6)
    assert X.trace() == (x.transpose()*G*y)[0,0]    # (7)  Trd o alpha = q, generic
    assert ((tau(A)*x).transpose()*G*y)[0,0] == (x.transpose()*G*(A*y))[0,0]   # (8)
    one_ = K(1)
    def E(i,j):
        return matrix(K, r, r, lambda k,l: one_ if (k==i and l==j) else K(0))
    cols = []
    for i in range(r):
        for j in range(r):
            M = E(i,j)*G
            assert M.trace() == G[i,j]              # (7b) on basis tensors
            cols.append([M[k,l] for k in range(r) for l in range(r)])
    Mat = matrix(K, r*r, r*r, cols)
    assert Mat.det() in (G.det()**r, -G.det()**r)   # (9) alpha invertible after inverting det G
    if r >= 2:
        for i in range(r):
            for j in range(r):
                if i != j:
                    assert E(i,i)*E(i,j) - E(i,j)*E(i,i) == E(i,j)
                    assert E(i,j)*E(j,i) - E(j,i)*E(i,j) == E(i,i) - E(j,j)
        B = matrix(K, r, r, lambda i,j: A[i,j])
        B[r-1,r-1] = -sum(A[i,i] for i in range(r-1))
        assert B.trace() == 0
        Dpart = matrix(K, r, r, lambda i,j: B[i,j] if i==j else K(0))
        Offpart = B - Dpart
        assert Dpart == sum(B[i,i]*(E(i,r-1)*E(r-1,i)-E(r-1,i)*E(i,r-1)) for i in range(r-1))
        assert Offpart == sum(B[i,j]*(E(i,i)*E(i,j)-E(i,j)*E(i,i)) for i in range(r) for j in range(r) if i != j)
        assert B == sum(B[i,j]*(E(i,i)*E(i,j)-E(i,j)*E(i,i)) for i in range(r) for j in range(r) if i != j) + sum(B[i,i]*(E(i,r-1)*E(r-1,i)-E(r-1,i)*E(i,r-1)) for i in range(r-1))
    return {"r": int(r), "ok": True, "nvars": int(len(names))}

res = [run(r) for r in [1,2,3,4]]
print("RESULT: " + json.dumps(res))
