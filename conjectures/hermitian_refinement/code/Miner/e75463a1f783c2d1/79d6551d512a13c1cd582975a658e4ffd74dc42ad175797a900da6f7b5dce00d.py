import itertools, json
# All q-values use denominator 16. Since q is modulo 2Z, numerators are modulo 32.
def add(a,c): return tuple((a[i]+c[i])%(8 if i==5 else 2) for i in range(6))
def qnum(a):
    u,v,x,y,w,s=a
    return (16*u*v+16*x*y-8*w+2*s*s) % 32

def bnum(a,c): return (qnum(add(a,c))-qnum(a)-qnum(c))%32

elems=list(itertools.product(range(2),range(2),range(2),range(2),range(2),range(8)))
h=[(1,0,0,0,1,0),(0,1,0,0,1,0),(1,1,1,1,1,0)]
H=[]
for coeff in itertools.product(range(2),repeat=3):
    H.append(tuple(sum(coeff[j]*h[j][i] for j in range(3)) % (8 if i==5 else 2) for i in range(6)))
assert len(set(H))==8
perp=[a for a in elems if all(bnum(a,hi)==0 for hi in h)]
expected=[(e,e,x,(x+e)%2,e,s) for e in range(2) for x in range(2) for s in range(8)]
assert len(perp)==32 and set(perp)==set(expected)
assert set(H)&set(perp)=={(0,0,0,0,0,0)}
G=[[bnum(hi,hj) for hj in h] for hi in h]
assert G==[[16,0,0],[0,16,0],[0,0,16]], G
# q_C(r,t,s)=r+rt+t/2+s^2/8 has numerator 16r+16rt+8t+2s^2.
def qCnum(r,t,s): return (16*r+16*r*t+8*t+2*s*s)%32
for a in perp:
    e,x,s=a[0],a[2],a[5]
    assert (e,e,x,(x+e)%2,e,s)==a
    assert qnum(a)==qCnum(x,e,s), (a,qnum(a),qCnum(x,e,s))
# Every element has exactly one decomposition as h+p.
decomp=[]
for hi in H:
    for p in perp:
        decomp.append(add(hi,p))
assert len(set(decomp))==256 and set(decomp)==set(elems)
for hi in H:
    for p in perp:
        assert bnum(hi,p)==0
        assert qnum(add(hi,p))==(qnum(hi)+qnum(p))%32
print(json.dumps({"size_A":256,"size_H":8,"size_perp":32,"unique_decompositions":len(set(decomp)),"gram_numerators":G,"q_checks":len(perp)}))
print("RESULT: "+json.dumps({"ok":True,"size":256,"perp":32},sort_keys=True))