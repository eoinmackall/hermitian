import itertools, json
# Exact F_2 computation for pi=(12)(34)(56)(78).
N=8
pi=[1,0,3,2,5,4,7,6]
def bit(x,i): return (x>>i)&1
def pix(x): return sum(1<<pi[i] for i in range(N) if bit(x,i))
def Phi(x):
    s1=bit(x,0)^bit(x,1)
    s2=bit(x,2)^bit(x,3)
    s3=bit(x,4)^bit(x,5)
    nu=bit(x,0)^bit(x,2)^bit(x,4)^bit(x,6)
    return s1|(s2<<1)|(s3<<2)|(nu<<3)
E=[x for x in range(1<<N) if x.bit_count()%2==0]
U={x^pix(x) for x in E}
assert len(E)==128 and len(U)==8
# Phi vanishes exactly on U, and induces a bijection E/U -> F_2^4.
assert {x for x in E if Phi(x)==0}==U
assert len({Phi(x) for x in E})==16
# The nonzero roots e_i+e_j have precisely the following avoided coordinate set.
root_pairs=[(i,j) for i in range(N) for j in range(i+1,N)]
root_masks=[Phi((1<<i)|(1<<j)) for i,j in root_pairs]
S=sorted(set(root_masks))
assert S==[1,2,3,4,5,6,8,9,10,11,12,13,14]
assert set(S)==set(range(1,16))-{7,15}
# Exhaustively count linear maps F_2^4 -> F_2^3 satisfying phi(s) != 0 for s in S.
def apply_phi(cols,x):
    y=0
    for k in range(4):
        if (x>>k)&1: y ^= cols[k]
    return y
valid=[]
for cols in itertools.product(range(8),repeat=4):
    if all(apply_phi(cols,x)!=0 for x in S): valid.append(cols)
assert len(valid)==336
# Independently check the kernel argument and the two cases of size GL(3,2).
counts={7:0,15:0}
for cols in valid:
    K={x for x in range(16) if apply_phi(cols,x)==0}
    assert K in ({0,7},{0,15})
    counts[min(K-{0})]+=1
assert counts=={7:168,15:168}
# |GL(3,2)| by exact enumeration of ordered bases.
def span(vecs):
    out={0}
    for v in vecs: out|={x^v for x in list(out)}
    return out
ordered_bases=[c for c in itertools.product(range(1,8),repeat=3) if len(span(c))==8]
assert len(ordered_bases)==168
result={'root_constraints':S,'excluded_nonzero':[7,15],'valid_maps':len(valid),'counts_by_kernel':counts,'gl_3_2_order':len(ordered_bases)}
print('RESULT: '+json.dumps(result,sort_keys=True))