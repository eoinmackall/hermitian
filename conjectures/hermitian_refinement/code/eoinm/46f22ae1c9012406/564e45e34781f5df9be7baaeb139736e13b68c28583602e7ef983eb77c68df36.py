import json

# Exact finite check of the only nontrivial arithmetic used in the proof.
# Claim A: for i=0, a^2/4 = 4/4 = 1 in Z.
i0 = (4 // 4)
ok_A = (i0 == 1)

# Claim B: for i=1 with m := a.h, (a+h)^2 = 4 + 2m + 2 = 6 + 2m.
#   6 + 2m is divisible by 4  <=>  m is odd; and for odd m, (6+2m)/4 = (m+3)/2 in Z.
window = list(range(-30, 31))
ok_B1 = all(((6 + 2*m) % 4 == 0)  for m in window if m % 2 != 0)
ok_B2 = all(((6 + 2*m) % 4 != 0)  for m in window if m % 2 == 0)
ok_B3 = all((6 + 2*m) == 4*((m + 3)//2) for m in window if m % 2 != 0)

# Claim C: y1^2/4 as a multiple of u for odd m equals (m+3)/2 (integer),
# i.e. the coefficient is integral exactly on the odd-m branch.
samples = {str(m): (6 + 2*m)//4 for m in window if m % 2 != 0 and abs(m) <= 6}

assert ok_A and ok_B1 and ok_B2 and ok_B3
print("RESULT: " + json.dumps({"A": ok_A, "B1": ok_B1, "B2": ok_B2,
                                "B3": ok_B3, "samples": samples}, sort_keys=True))
