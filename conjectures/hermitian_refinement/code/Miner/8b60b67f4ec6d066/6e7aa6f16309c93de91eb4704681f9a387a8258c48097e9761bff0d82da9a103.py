import json

# Exhaustive check for one (a,u,v) block.  All quadratic-form values are
# represented by their numerator over 8, and equality mod 2Z means equality mod 16.
def q_num(a, u, v, j):
    if j == 1:
        return -a*a + 2*(u*u + v*v)
    return -a*a + 4*u*v

def h_shift(state, t):
    a, u, v = state
    return ((a + 2*t) % 8, (u + t) % 4, (v + t) % 4)

report = {}
for j in (1, 2, 3, 4):
    states = [(a,u,v) for a in range(8) for u in range(4) for v in range(4)
              if (a - u - v) % 4 == 0]
    assert len(states) == 32
    # H is contained in H^perp, and q vanishes on H.
    for t in range(4):
        h = h_shift((0,0,0), t)
        assert q_num(*h, j) % 16 == 0
    # Orthogonality makes q constant on H-cosets; r=a-2u labels exactly the cosets.
    by_r = {r: [] for r in range(8)}
    for x in states:
        r = (x[0] - 2*x[1]) % 8
        by_r[r].append(x)
        for t in range(4):
            y = h_shift(x, t)
            assert y in states
            assert (y[0] - 2*y[1]) % 8 == r
            assert (q_num(*y, j) - q_num(*x, j)) % 16 == 0
    for r, fiber in by_r.items():
        assert len(fiber) == 4
        x0 = fiber[0]
        assert set(fiber) == {h_shift(x0,t) for t in range(4)}
        # Canonical section: (a,u,v)=(r,0,r mod 4).
        sec = (r, 0, r % 4)
        assert sec in fiber
        target_num = r*r if j == 1 else -r*r
        assert q_num(*sec, j) % 16 == target_num % 16
    report[f"j{j}"] = {"states": len(states), "r_fibers": {str(r): len(by_r[r]) for r in range(8)}}

print(json.dumps(report, sort_keys=True))
print("RESULT: " + json.dumps({"ok": True, "report": report}, sort_keys=True))