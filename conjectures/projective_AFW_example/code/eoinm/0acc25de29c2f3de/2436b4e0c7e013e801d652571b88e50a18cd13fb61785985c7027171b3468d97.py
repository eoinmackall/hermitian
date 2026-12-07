import json

# Lemma 9c5069 with n=4:  int_X b^2 u = (2k/4)(v.w) = k*(v.w)/2.
# Hypothesis: k odd and v.w == 2 (mod 4), i.e. v.w = 2*m with m ODD.
# Then value = k*m: product of two odds => odd. Verify by exhaustive finite check
# over a representative range (the parity argument is case-free; this just
# confirms the arithmetic bookkeeping).
ok = True
counter = []
count = 0
for k in range(-25, 26):
    if k % 2 == 0:
        continue
    for vw in range(-40, 41):
        if vw % 4 != 2:      # in Python vw % 4 is always in {0,1,2,3}; this picks vw == 2 mod 4
            continue
        count += 1
        num = k * vw
        if num % 2 != 0:
            continue
        val = num // 2       # value (k/2)*vw with vw even; integral
        assert 2 * val == num
        if val % 2 == 0:
            ok = False
            counter.append((k, vw, val))
print("checked pairs:", count, "all odd:", ok, "counterexamples:", counter[:10])
print("RESULT: " + json.dumps({"checked_pairs": count, "all_odd": ok}))
