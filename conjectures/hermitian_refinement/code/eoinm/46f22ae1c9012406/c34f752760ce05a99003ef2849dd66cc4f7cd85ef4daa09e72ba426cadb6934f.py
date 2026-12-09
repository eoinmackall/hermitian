import json
# Confirm the exact rank arithmetic the proof's remark cites, on the faithful
# Kunneth tensor of the two factor Betti sequences, with assertions.
bS=[1,0,22,0,1]      # a5047c
bE=[1,2,1,0,0]       # real 2-torus (H^i=0 for i>2)
from collections import defaultdict
H=defaultdict(int)
for i in range(len(bS)):
    for j in range(len(bE)):
        H[i+j]+=bS[i]*bE[j]
HX=[H.get(k,0) for k in range(9)]
assert HX[0]==1 and HX[1]==2 and HX[2]==23 and HX[3]==44 and HX[4]==23 and HX[5]==2 and HX[6]==1, HX
# H^2 terms: bS[2]*bE[0] + bS[1]*bE[1] + bS[0]*bE[2] = 22 + 0 + 1 = 23
assert HX[2]==bS[2]*bE[0]+bS[1]*bE[1]+bS[0]*bE[2]==23
# H^4 terms: bS[4]*bE[0] + bS[2]*bE[2] + bS[0]*bE[4] = 1 + 22 + 0 = 23
assert HX[4]==bS[4]*bE[0]+bS[2]*bE[2]+bS[0]*bE[4]==23
print("RESULT: "+json.dumps({"HX":HX,"H2":[22,0,1],"H4":[1,22,0]},sort_keys=True))
