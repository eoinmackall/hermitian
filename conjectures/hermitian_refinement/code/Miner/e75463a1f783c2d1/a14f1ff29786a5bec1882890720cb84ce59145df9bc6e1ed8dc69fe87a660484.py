import json
from fractions import Fraction as F

def terms(a,b,c,d,e,f):
    return [
        -F(1,2)*sum(x*x for x in a),
        -F(e*e,8),
        -F(5,4)*(b[0]**2+b[1]**2),
        -F(3,2)*b[2]**2,
        -F(1,4)*(b[3]**2+b[4]**2),
        -F(1,2)*sum(x*y for x,y in zip(a,b)),
        -F(1,2)*b[2]*(b[0]+b[1]),
        -c-F(3,2)*d*d-c*d,
        -F(7,8)*f*f,
        c*b[0],
        F(d,2)*(2*b[0]+2*b[1]+3*b[2]),
        F(f,2)*(b[0]+b[1]+b[2])
    ]

def q(a,b,c,d,e,f):
    return sum(terms(a,b,c,d,e,f))

a1=([2,2,2,0,2],[2,2,2,0,2],1,0,0,4)
a2=([2,2,2,1,1],[2,2,2,0,2],1,0,0,4)
a3=([2,2,2,1,1],[2,2,2,2,0],1,0,0,4)
a4=([1,2,2,0,2],[2,2,2,0,2],1,0,2,4)
def add(x,y):
    return ([i+j for i,j in zip(x[0],y[0])],[i+j for i,j in zip(x[1],y[1])],x[2]+y[2],x[3]+y[3],x[4]+y[4],x[5]+y[5])
out={}
for name,x,expected in [('a1+a4',add(a1,a4),1),('a2+a4',add(a2,a4),0),('a3+a4',add(a3,a4),0)]:
    val=q(*x)
    ts=terms(*x)
    assert len(ts)==12 and val==sum(ts)
    assert (val-expected)%2==0
    out[name]={'coordinates':[x[0],x[1],x[2],x[3],x[4],x[5]],'terms':[str(t) for t in ts],'value':str(val),'mod_2Z':str(val%2)}
print('RESULT: '+json.dumps(out,sort_keys=True))