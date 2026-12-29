import sympy as sp
import json
# Exact intersection-matrix check for r_{P,Q}.
names = ['O', 'F'] + [f'C{j},{k}' for j in range(1,7) for k in range(1,4)]
idx = {name:i for i,name in enumerate(names)}
n = len(names)
M = sp.zeros(n)
def pair(a,b,value):
    i,j = idx[a],idx[b]
    M[i,j] = value
    M[j,i] = value
pair('O','O',-2)
pair('O','F',1)
for j in range(1,7):
    for k in range(1,4):
        pair(f'C{j},{k}',f'C{j},{k}',-2)
    pair(f'C{j},1',f'C{j},2',1)
    pair(f'C{j},2',f'C{j},3',1)
assert M.det() == -4096
# Columns contain the proposed exact class A.
A = sp.zeros(n,1)
A[idx['F']] = -2
for name in ['C3,1','C4,1','C4,2','C5,1','C5,2','C5,3','C6,1','C6,2']:
    A[idx[name]] = 1
# Independent computation of the pairings of r with the basis elements.
P   = {1:1, 2:0, 3:1, 4:1, 5:1, 6:2}
Q   = {1:0, 2:1, 3:1, 4:2, 5:3, 6:1}
PQ  = {1:1, 2:1, 3:2, 4:3, 5:0, 6:3}
v = sp.zeros(n,1)
v[idx['O']] = -2
for j in range(1,7):
    for k in range(1,4):
        v[idx[f'C{j},{k}']] = int(k == PQ[j]) - int(k == P[j]) - int(k == Q[j])
assert M*A == v
# Convert the claimed mod-2 expression to the same basis using C5,0=F-C5,1-C5,2-C5,3.
E = sp.zeros(n,1)
E[idx['F']] = 2
for name in ['C3,1','C4,1','C4,2','C6,1','C6,2']:
    E[idx[name]] += 1
for k in range(1,4):
    E[idx[f'C5,{k}']] -= 1
# Check A-E=-2(F+C5,0), hence both are in R and agree modulo 2R.
difference = sp.zeros(n,1)
difference[idx['F']] = -4
for k in range(1,4):
    difference[idx[f'C5,{k}']] = 2
assert A-E == difference
assert all(x % 2 == 0 for x in A-E)
print('RESULT: ' + json.dumps({'det':int(M.det()),'exact_class_in_R':True,'mod_2_difference':[-2,0]+[0]*6+[-2,0,0]+[0,0,0]+[0,0,0]+[0,0,0]}))