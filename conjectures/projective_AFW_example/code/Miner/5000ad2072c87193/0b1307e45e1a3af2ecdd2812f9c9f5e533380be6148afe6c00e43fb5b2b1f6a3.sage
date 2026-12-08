# Final clean exhaustive check, written as asserts only, restating the target statement:
# for every group Gamma of order 32 and every central involution z with Gamma/<z> ~ (Z/4)^2,
# Gamma has an irreducible complex rep with z acting as -1 and dimension <= 4.
gapsrc = r'''
Q := AbelianGroup([4,4]);
Assert(1, AbelianInvariants(Q) = [4,4] and Size(Q) = 16 and Exponent(Q) = 4);
target := IdGroup(Q);
realizations := 0;
groupsseen := [];
for idx in [1..Length(AllSmallGroups(32))] do
  G := AllSmallGroups(32)[idx];
  Assert(1, Size(G) = 32);
  for g in Elements(Center(G)) do
    if Order(g) = 2 then
      N := NormalClosure(G, Subgroup(G,[g]));
      if Size(N) = 2 and IdGroup(G/N) = target then
        realizations := realizations + 1;
        reps := List(ConjugacyClasses(G), Representative);
        pos2 := 0;
        for j in [1..Length(reps)] do if reps[j] = g then pos2 := j; fi; od;
        Assert(1, pos2 > 0);
        degs := [];
        for chi in Irr(G) do
          if chi[pos2] = -Degree(chi) then Add(degs, Degree(chi)); fi;
        od;
        Assert(1, Length(degs) >= 1);                  # existence
        Assert(1, Minimum(degs) <= 4);                 # the claim: dim <= 4
        Assert(1, Sum(List(degs, d -> d^2)) = 16);     # sum of squares = |Gamma/<z>|
        Add(groupsseen, [IdGroup(G)[2], SortedList(degs)]);
      fi;
    fi;
  od;
od;
Print("REALIZATIONS=", realizations, " GROUPS=", Set(groupsseen), "\n");
Assert(1, realizations > 0);
'''
open("/tmp/final.g","w").write(gapsrc)
out = gap.eval('Read("/tmp/final.g");')
print("RESULT: " + __import__("json").dumps({"out": out[:6000]}))
