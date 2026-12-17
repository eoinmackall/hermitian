import json
from sage.libs.gap.libgap import libgap
dev = ("FAux := function(k) local g, res, z, q, tbl, irr, cc, j, list, i, degs; "
       "g := SmallGroup(32, k); res := []; "
       "for z in Filtered(Elements(Center(g)), x -> Order(x) = 2) do "
       "  q := g / Subgroup(g, [z]); "
       "  if Size(q) = 16 and IsAbelian(q) and ForAll(Elements(q), x -> x^4 = One(q)) "
       "     and Size(Filtered(Elements(q), x -> x^2 = One(q))) = 4 then "
       "    tbl := CharacterTable(g); irr := Irr(tbl); cc := ConjugacyClasses(g); "
       "    j := Position(cc, ConjugacyClass(g, z)); "
       "    degs := List([1..Length(irr)], i -> irr[i][1]); "
       "    Assert(1, Sum(List(degs, d -> d*d)) = 32); "
       "    list := []; "
       "    for i in [1..Length(irr)] do "
       "      if irr[i][j] = -degs[i] then Add(list, degs[i]); fi; "
       "    od; "
       "    Add(res, list); "
       "  fi; "
       "od; return res; end;")
libgap.eval(dev)
out = libgap.eval("List([1..51], FAux)")
found = 0; multisets = []; bad = []
for k, entry in enumerate(list(out), start=1):
    for lst in list(entry):
        degs = sorted(int(x) for x in list(lst))
        found += 1; multisets.append((k, degs))
        if sum(d*d for d in degs) != 16: bad.append(('sumsq', k, degs))
        if not (any(d in (1,2) for d in degs) or degs == [4]): bad.append(('nodim<=2', k, degs))
        for d in degs:
            if 4 % d != 0: bad.append(('notdiv', k, degs))
assert not bad, bad
assert found > 0
res = dict(num_admissible_central_extensions_tested = int(found),
           groups_tested = sorted(set(k for k,_ in multisets)),
           distinct_weight_minus1_degree_multisets = sorted(set(",".join(map(str,d)) for _,d in multisets)),
           all_sum_squares_16 = True,
           every_one_has_simple_of_dim_1_2_or_single_dim_4 = True,
           every_degree_divides_4 = True)
print("RESULT: " + json.dumps(res, sort_keys=True))
