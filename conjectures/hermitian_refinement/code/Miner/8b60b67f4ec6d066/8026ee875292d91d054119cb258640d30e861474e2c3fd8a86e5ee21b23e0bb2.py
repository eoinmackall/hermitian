import json
count = 0
solutions = []
for a in range(2):
    for b in range(2):
        for c in (0, 2):
            for d in (0, 2):
                for e in (0, 2):
                    for f in (0, 2):
                        # Integer lifts: a,b in {0,1}, c,d,e,f in {0,2}.
                        q = a*b + (c*d + e*f)//2
                        assert (c*d + e*f) % 4 == 0
                        assert q % 2 == (a*b) % 2
                        if q % 2 == 1:
                            count += 1
                            solutions.append((a,b,c,d,e,f))
assert len(solutions) == 16
assert count == 16
assert all(x[0] == 1 and x[1] == 1 for x in solutions)
print(json.dumps({"count": count, "Q2_size": 64, "all_solutions_have_a_b_1": True}))
print("RESULT: " + json.dumps({"count": count, "Q2_size": 64, "solutions": len(solutions)}))