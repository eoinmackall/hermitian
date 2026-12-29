import itertools, json
R = range(4)
pairs = list(itertools.product(R, repeat=2))
product_counts = [sum((u*v) % 4 == r for u,v in pairs) for r in R]
square_counts = [sum((u*u) % 4 == r for u in R) for r in R]
assert product_counts == [8,2,4,2]
assert square_counts == [2,2,0,0]
X_counts = [sum((a*b - ap*bp) % 4 == x for a,b in pairs for ap,bp in pairs) for x in R]
# X here is ab-a'b'; negating it permutation swaps residues 1 and 3.
Y_counts = [sum((dp*dp - d*d) % 4 == y for d in R for dp in R) for y in R]
assert X_counts == [88,48,72,48]
assert Y_counts == [8,4,0,4]
M_counts = [sum((a*b - d*d + ap*bp + cp*cp) % 4 == m
                for a,b,d,ap,bp,cp in itertools.product(R, repeat=6)) for m in R]
assert M_counts == [1088,1024,960,1024]
formula_count = sum(X_counts[x] * Y_counts[(2-x) % 4] for x in R)
assert formula_count == 960
print("RESULT: " + json.dumps({"product_counts": product_counts, "square_counts": square_counts, "X_counts_up_to_negation": X_counts, "Y_counts": Y_counts, "numerator_counts": M_counts, "formula_q1_count": formula_count, "final_count": 128*formula_count}, sort_keys=True))