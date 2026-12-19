import itertools, json
G = [[0,4,2,2],[4,0,0,0],[2,0,4,0],[2,0,0,4]]
F2 = list(itertools.product(range(2), repeat=4))
def dot(a,b):
    return sum(a[i]*G[i][j]*b[j] for i in range(4) for j in range(4))
def q(a):
    assert dot(a,a) % 4 == 0
    return (dot(a,a)//4) % 2
# Check the closed formula used in the proof on all 16 residue classes.
for a,b,c,d in F2:
    assert q((a,b,c,d)) == ((c+d+a*c+a*d)%2)
    assert q((a,b,c,d)) == (((a+1)*(c+d))%2)
# Check the polar bilinear identity for every pair of residue classes.
for a,b,c,d in F2:
    for e,f,g,h in F2:
        x=(a,b,c,d); y=(e,f,g,h)
        xy=tuple((x[i]+y[i])%2 for i in range(4))
        beta=(a*(g+h)+e*(c+d))%2
        assert (q(xy)+q(x)+q(y))%2 == beta
zeros=[x for x in F2 if q(x)==0]
ones=[x for x in F2 if q(x)==1]
assert len(F2)==16
assert len(zeros)==12
assert len(ones)==4
result={"zero_count":len(zeros),"one_count":len(ones),"ones":ones}
print("RESULT: "+json.dumps(result,sort_keys=True))