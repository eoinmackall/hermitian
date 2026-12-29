import json
from collections import Counter

# Direct enumeration of the original problem.
original = set()
for a in range(4):
    for b in range(4):
        for ap in range(4):
            for bp in range(4):
                for c in range(0, 8, 2):
                    for cp in range(0, 8, 2):
                        N = -4*a*b - c*c + 4*ap*bp + cp*cp
                        if N % 16 == 0:
                            original.add((a,b,ap,bp,c,cp))
assert len(original) == 1088

# Exact reduction: c=2u, c'=2v, and q0=0 iff
# a'b'-ab+v^2-u^2 = 0 (mod 4).
reduced = set()
for a in range(4):
    for b in range(4):
        for ap in range(4):
            for bp in range(4):
                for u in range(4):
                    for v in range(4):
                        if (ap*bp-a*b+v*v-u*u) % 4 == 0:
                            reduced.add((a,b,ap,bp,2*u,2*v))
assert reduced == original
assert len(reduced) == 1088

# Product and square-difference distributions used in the hand count.
P = [0]*4
for a in range(4):
    for b in range(4):
        P[(a*b) % 4] += 1
T = [0]*4
for u in range(4):
    for v in range(4):
        T[(v*v-u*u) % 4] += 1
R = [0]*4
for p in range(4):
    for pp in range(4):
        R[(pp-p) % 4] += P[p]*P[pp]
assert P == [8,2,4,2]
assert T == [8,4,0,4]
assert R == [88,48,72,48]
contributions = [T[d]*R[(-d) % 4] for d in range(4)]
assert contributions == [704,192,0,192]
assert sum(contributions) == len(original) == 1088
result = {'count': len(original), 'P': P, 'T': T, 'R': R,
          'contributions': contributions, 'reduced_equals_original': True}
print('RESULT: ' + json.dumps(result, sort_keys=True))