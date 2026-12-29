import json
# Verify the explicit contradiction certificate by exact GF(2)-linear algebra.
# Bit 4*(j-1)+k represents x_{j,k}.
def X(j,k): return 1 << (4*(j-1)+(k%4))
def XOR(*vs):
    z=0
    for v in vs: z ^= v
    return z
s=[XOR(*(X(j,k) for k in range(4))) for j in range(1,7)]
C=XOR(X(1,1),X(3,1),X(4,1),X(5,1),X(6,1),X(6,3))
D=XOR(X(2,1),X(3,1),X(4,1),X(4,3),X(5,3),X(6,1))
E=XOR(s[0],X(3,1),X(4,1),X(4,2),X(5,0),X(6,1),X(6,2))
G=XOR(X(2,1),X(2,2),X(3,1),X(3,2),X(5,2),X(5,3),X(6,1),X(6,2))
J=XOR(X(3,1),X(3,2),X(5,1),X(5,2),X(6,1),X(6,3))
U=XOR(X(1,1),X(1,2),X(4,1),X(4,2),X(6,1),X(6,3))
W=XOR(X(2,2),X(2,3),X(3,1),X(3,2),X(5,2),X(5,3),X(6,2),X(6,3))
xiP=XOR(*(X(j,k) for j in (1,3,4,5) for k in (1,3)))
xiQ=XOR(*(X(j,k) for j in (2,3,5,6) for k in (1,3)))
rels=[XOR(s[j-1],s[0]) for j in range(2,7)]
alpha=(1,0,1,1,1,2); beta=(0,1,1,2,3,1)
# Each equation is represented by (coefficient mask of 41 variables, constant).
# Variables are r_0..r_23, s,t,delta, p,q,p',q', and ten relation coefficients.
def equation(kind):
    rows=[(0,0) for _ in range(48)]
    fixed=U if kind==1 else W
    offset=0 if kind==1 else 24
    for i in range(24): rows[offset+i]=(0,(fixed>>i)&1)
    # Add r + shift(r).
    amounts=alpha if kind==1 else beta
    multiplier=1 if kind==1 else 2
    for i in range(24):
        j,k=divmod(i,4)
        shifted=4*j+((k+multiplier*amounts[j])%4)
        for row in (i,shifted):
            coeff,const=rows[offset+row]
            rows[offset+row]=((coeff^(1<<i)),const)
    # Add the other named terms and an arbitrary element of K.
    terms=((C,24),(E,25),(xiP,27),(xiQ,28)) if kind==1 else ((J,24),(G,25),(D,26),(xiP,29),(xiQ,30))
    for vec,var in terms:
        for i in range(24):
            if (vec>>i)&1:
                coeff,const=rows[offset+i]
                rows[offset+i]=(coeff^(1<<var),const)
    # Add arbitrary relation lifts.
    for q,rel in enumerate(rels):
        base=31 if kind==1 else 36
        for i in range(24):
            if (rel>>i)&1:
                coeff,const=rows[offset+i]
                rows[offset+i]=(coeff^(1<<(base+q)),const)
    return rows
first=equation(1); second=equation(2)
# Certificate: all eight coordinate equations of the first congruence for
# j=3,4, plus second-congruence coordinates (j,k)=(2,0),(2,2).
selected_first=[4*(j-1)+k for j in (3,4) for k in range(4)]
selected_second=[4*(2-1)+k for k in (0,2)]
combined=(0,0)
for i in selected_first:
    coeff,const=first[i]
    combined=(combined[0]^coeff,combined[1]^const)
for i in selected_second:
    coeff,const=second[24+i]
    combined=(combined[0]^coeff,combined[1]^const)
assert combined==(0,1), combined
# Independently verify the two needed coefficient cancellations for the
# constants: sum(U over j=3,4)=0 and sum(W at (2,0),(2,2))=1.
assert sum((U>>i)&1 for i in selected_first)%2==0
assert sum((W>>i)&1 for i in selected_second)%2==1
print('RESULT: '+json.dumps({'certificate':'first j=3,4; second (j,k)=(2,0),(2,2)','combined_variable_mask':combined[0],'combined_constant':combined[1],'status':'verified'},sort_keys=True))
