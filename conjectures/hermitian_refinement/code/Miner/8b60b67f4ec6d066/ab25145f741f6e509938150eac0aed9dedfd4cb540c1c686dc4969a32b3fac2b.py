import json
from collections import Counter, deque

# Integers 0,...,63 encode vectors of F_2^6 by their six coordinates.
# Bits 0,1,2 encode V; bits 3,4,5 encode W.
N = 64
R = set(range(1, 8)) | {1 << (3+j) for j in range(3)}
assert len(R) == 10

# A subspace S is encoded by the bit mask whose set bits are its vectors.
# Bit 0 alone encodes {0}. Adding v outside S gives the span of S and v.
start = 1
seen = {start}
queue = deque([start])
while queue:
    mask = queue.popleft()
    vectors = [x for x in range(N) if (mask >> x) & 1]
    for v in range(1, N):
        if not ((mask >> v) & 1):
            enlarged = mask
            for x in vectors:
                enlarged |= 1 << (x ^ v)
            if enlarged not in seen:
                seen.add(enlarged)
                queue.append(enlarged)

all_counts = Counter()
avoid_counts = Counter()
for mask in seen:
    size = mask.bit_count()
    d = (size - 1).bit_length()
    assert size == 1 << d and 0 <= d <= 6
    all_counts[d] += 1
    vectors = [x for x in range(N) if (mask >> x) & 1]
    assert len(vectors) == size
    if not any(x in R for x in vectors):
        avoid_counts[d] += 1

# Every subspace is unreachable only if its basis cannot be built by this
# construction; conversely every construction gives a subspace. Thus these
# are exhaustive checks of all 2825 subspaces of F_2^6.
assert len(seen) == 2825
assert [all_counts[d] for d in range(7)] == [1, 63, 651, 1395, 651, 63, 1]
assert [avoid_counts[d] for d in range(7)] == [1, 53, 379, 343, 0, 0, 0]
assert sum(avoid_counts.values()) == 776

result = {
    "subspaces_examined": len(seen),
    "avoiding_R_by_dimension_d_0_to_6": [avoid_counts[d] for d in range(7)],
    "total_avoiding_R": sum(avoid_counts.values()),
}
print("RESULT: " + json.dumps(result, sort_keys=True))