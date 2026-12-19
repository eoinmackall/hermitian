import json, itertools
M = Matrix(ZZ,4,4,[4,6,0,0, 6,4,6,4, 0,6,4,0, 0,4,0,0])
E = [vector(ZZ,[1 if j==i else 0 for j in range(4)]) for i in range(4)]
e1,e2,e3,e4 = E
f  =  4*e1 - 2*e2 + 2*e3 - 3*e4
x  = -3*e1 + 2*e2 -   e3 + 2*e4
res={}
res['f']=list(map(int,f)); res['x']=list(map(int,x))
assert list(f)==[4,-2,2,-3] and list(x)==[-3,2,-1,2]

# --- (A) corrected coordinate identity for e1 - a f - b x, checked for all (a,b) in [-3,3]^2
def closed(a,b): return vector(ZZ,[1-4*a+3*b, 2*a-2*b, -2*a+b, 3*a-2*b])
bad=[]
for a in range(-3,4):
    for b in range(-3,4):
        if e1-a*f-b*x != closed(a,b): bad.append((a,b))
assert bad==[]
res['identity_holds_all_49_pairs']=True
# the previously (wrongly) displayed formula (1+3a,-2a-2b,2a+b,3a-2b) disagrees on 48 of the 49
def wrong(a,b): return vector(ZZ,[1+3*a, -2*a-2*b, 2*a+b, 3*a-2*b])
nwrong=sum(1 for a in range(-3,4) for b in range(-3,4) if e1-a*f-b*x != wrong(a,b))
res['old_formula_disagreements_out_of_49']=nwrong
res['old_formula_examples']=[[a,b,list(map(int,e1-a*f-b*x)),list(map(int,wrong(a,b)))]
                             for (a,b) in [(1,0),(0,1),(1,1)]]

# --- (B) reduction: e1 in Zf+Zx+2Lambda  <=>  exists (a,b) in {0,1}^2 with e1-af-bx in 2Lambda
def in2L(w): return all(int(c)%2==0 for c in w)
sols=[(a,b) for a in (0,1) for b in (0,1) if in2L(e1-a*f-b*x)]
assert sols==[]
res['four_case_solutions']=sols
# coordinate-wise: third coordinate -2a+b even => b even => b=0; then first coordinate 1-4a odd
for a in (0,1):
    assert (-2*a+0)%2==0 and (1-4*a)%2==1
    assert (-2*a+1)%2==1
res['coord_check']=True
brute=[(a,b) for a in range(-12,13) for b in range(-12,13) if in2L(e1-a*f-b*x)]
assert brute==[]
res['brute_solutions']=brute

# --- (C) F2 linear algebra in Lambda/2Lambda = (Z/2)^4
W=VectorSpace(GF(2),4)
bar=lambda v: W(vector(GF(2),[int(c)%2 for c in v]))
fb,xb,eb=bar(f),bar(x),bar(e1)
assert list(fb)==[0,0,0,1] and list(xb)==[1,0,1,0] and list(eb)==[1,0,0,0]
assert fb!=0 and xb!=0 and fb!=xb           # f,x Z-independent
V=W.span([fb,xb]); assert V.dimension()==2
assert eb not in V
# the four combinations a*fb+b*xb, a,b in {0,1}: none equals eb
combos={tuple(int(c) for c in list(a*fb+b*xb)) for a in (GF(2)(0),GF(2)(1)) for b in (GF(2)(0),GF(2)(1))}
assert (1,0,0,0) not in combos and len(combos)==4
res['fbar']=[0,0,0,1]; res['xbar']=[1,0,1,0]; res['e1bar']=[1,0,0,0]
res['dim_span_f_x']=int(V.dimension()); res['span_size']=int(V.cardinality()); res['e1_in_span']=False

# --- (D) pairings (consistency of the data with the source paper; unused in the argument)
def p(u,v): return int(u*M*v)
assert p(f,f)==0 and p(x,x)==-8 and p(f,x)==8 and p(e1,f)==4
res['pairings']={'f.f':0,'x.x':-8,'f.x':8,'e1.f':4}
res['rank_f_x']=int(matrix(ZZ,[list(f),list(x)]).rank())

def clean(o):
    if isinstance(o,(list,tuple)): return [clean(z) for z in o]
    if isinstance(o,dict): return {str(k):clean(v) for k,v in o.items()}
    if isinstance(o,bool): return bool(o)
    return int(o)
print("RESULT: " + json.dumps(clean(res), sort_keys=True))
