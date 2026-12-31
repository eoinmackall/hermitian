import sympy as sp
import json
# Exact symbolic check in the Hodge basis W_i, Z_i=conjugate(W_i).
names=['W1','Z1','W2','Z2','W3','Z3']
idx={n:i for i,n in enumerate(names)}
t1,t1c,t2,t2c,t3,t3c=sp.symbols('t1 t1c t2 t2c t3 t3c')
d1,d2,d3=t1-t1c,t2-t2c,t3-t3c

def wedge(x,y):
    out={}
    for tx,cx in x.items():
        for ty,cy in y.items():
            if set(tx)&set(ty):
                continue
            arr=list(tx)+list(ty)
            sign=1
            for i in range(len(arr)):
                for j in range(len(arr)-1):
                    if arr[j]>arr[j+1]:
                        arr[j],arr[j+1]=arr[j+1],arr[j]
                        sign=-sign
            key=tuple(arr)
            out[key]=sp.expand(out.get(key,0)+cx*cy*sign)
            if out[key]==0:
                del out[key]
    return out

def add(*xs):
    out={}
    for x in xs:
        for key,c in x.items():
            out[key]=sp.expand(out.get(key,0)+c)
            if out[key]==0:
                del out[key]
    return out

def scale(c,x):
    return {key:sp.expand(c*val) for key,val in x.items() if sp.expand(c*val)!=0}

def gen(name):
    return {(idx[name],):sp.Integer(1)}

def ab(t,tc,d,W,Z):
    a=scale(t/d,{(idx[Z],):1})
    a=add(a,scale(-tc/d,{(idx[W],):1}))
    b=add(scale(1/d,{(idx[W],):1}),scale(-1/d,{(idx[Z],):1}))
    return a,b

a1,b1=ab(t1,t1c,d1,'W1','Z1')
a2,b2=ab(t2,t2c,d2,'W2','Z2')
a3,b3=ab(t3,t3c,d3,'W3','Z3')
A=wedge(a1,a3)
B=wedge(b1,b3)
C=wedge(a2,a3)
D=scale(-1,wedge(b2,b3))
v=add(A,B,C,D)
vv=wedge(v,v)
key=(idx['W1'],idx['W2'],idx['W3'],idx['Z3'])
coeff=sp.simplify(vv.get(key,0)/4)
expected=(t1c+t2c)/(2*d1*d2*d3)
assert sp.simplify(coeff-expected)==0, (coeff,expected)
print('Extracted coefficient of W1*W2*W3*Z3 in v^2/4 matches (conj(t1)+conj(t2))/(2*d1*d2*d3).')
print('RESULT: '+json.dumps({'hodge_coefficient_assertion_passed':True},sort_keys=True))