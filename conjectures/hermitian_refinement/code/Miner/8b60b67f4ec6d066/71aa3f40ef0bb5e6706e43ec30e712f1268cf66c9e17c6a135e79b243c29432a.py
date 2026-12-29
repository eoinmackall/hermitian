import json

expected = {
    (12,1,0,0),(8,2,0,0),(4,3,0,0),(0,4,0,0),
    (14,0,1,0),(10,1,1,0),(6,2,1,0),(2,3,1,0),
    (12,0,2,0),(8,1,2,0),(4,2,2,0),(0,3,2,0),
    (8,0,0,1),(4,1,0,1),(0,2,0,1),
    (6,0,1,1),(2,1,1,1),(0,0,0,2)
}
solutions = set()
for n in range(3):
    for m in range(3):
        if m + n > 2:
            continue
        for l in range(15):
            for k in range(15):
                if k + l > 14:
                    continue
                if k + 4*l + 2*m + 8*n == 16:
                    solutions.add((k,l,m,n))
assert solutions == expected, (sorted(solutions), sorted(expected))
assert len(solutions) == 18
print("RESULT: " + json.dumps({"solution_count": len(solutions), "exact_match": True}, sort_keys=True))