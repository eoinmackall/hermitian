import json

res = {}

# i = 0: y0 = a, y0^2 = a^2 = 4; need 4 | 4
res["i0_div4"] = (4 % 4 == 0)

# i = 1: y1 = a+h, y1^2 = a^2 + 2*a.h + h^2 = 4 + 2m + 2 = 6 + 2m, m = a.h
# Check (on the window m in [-12,12]): 4 | (6+2m)  <=>  m odd
odd_ok  = all(((6 + 2*m) % 4 == 0)  for m in range(-12, 13) if (m % 2) != 0)
even_ok = all(((6 + 2*m) % 4 != 0)  for m in range(-12, 13) if (m % 2) == 0)
res["odd_ok"] = odd_ok
res["even_ok"] = even_ok

# Exact identity for odd m = 2k+1:  6 + 2m = 4(k+2), i.e. (m+3)/2 = (6+2m)/4 is an integer
res["identity_check"] = all((6 + 2*(2*k + 1)) == 4*(k + 2) for k in range(-20, 21))

# y1^2/4 in H^4(S,Z) value for odd m: (m+3)/2 * u, integer multiple of u
res["y1sq_over4_values"] = {str(m): (6 + 2*m)//4 for m in range(-12, 13) if (m % 2) != 0}

assert res["i0_div4"] and res["odd_ok"] and res["even_ok"] and res["identity_check"]
print("RESULT: " + json.dumps(res, sort_keys=True))
