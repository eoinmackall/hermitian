import json
G = [[4,6,0,0],[6,4,6,4],[0,6,4,0],[0,4,0,0]]
def dot(x,y):
    return sum(x[i]*G[i][j]*y[j] for i in range(4) for j in range(4))
zeros=[]
values={}
for mask in range(16):
    x=[(mask>>i)&1 for i in range(4)]
    n=dot(x,x)
    assert n%4==0
    q=(n//4)%2
    values[tuple(x)]=q
    if q==0:
        zeros.append(tuple(x))
# Check descent on all vectors whose coordinates are representatives of F2 classes:
# x+2y has same q for all x,y in {0,1}^4.
for mx in range(16):
    x=[(mx>>i)&1 for i in range(4)]
    for my in range(16):
        y=[(my>>i)&1 for i in range(4)]
        z=[x[i]+2*y[i] for i in range(4)]
        assert dot(z,z)%4==0
        assert (dot(z,z)//4)%2 == values[tuple(x)]
result={
    'zero_count':len(zeros),
    'zeros':zeros,
    'q_values':[[list(k),v] for k,v in sorted(values.items())]
}
print('RESULT: '+json.dumps(result,sort_keys=True))