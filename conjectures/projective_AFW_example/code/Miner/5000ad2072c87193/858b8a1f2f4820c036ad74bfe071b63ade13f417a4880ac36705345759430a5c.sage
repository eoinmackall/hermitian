# Independent check of the two numerical inputs to the proof, using only GAP's
# ordinary character tables: sum of squares of ALL degrees = 32, sum over the
# z-trivial irreps = 16 (= |(Z/4)^2|), hence sum over the z=-1 irreps = 16.
gapsrc = r'''
Q := AbelianGroup([4,4]);
Assert(1, AbelianInvariants(Q) = [4,4]);
target := IdGroup(Q);
n := 0;
for idx in [1..Length(AllSmallGroups(32))] do
  G := AllSmallGroups(32)[idx];
  for g in Elements(Center(G)) do
    if Order(g) = 2 then
      N := NormalClosure(G, Subgroup(G,[g]));
      if Size(N) = 2 and IdGroup(G/N) = target then
        n := n + 1;
        reps := List(ConjugacyClasses(G), Representative);
        p := 0;
        for j in [1..Length(reps)] do if reps[j] = g then p := j; fi; od;
        Assert(1, p > 0);
        tot := 0; triv := 0; sgn := 0; sgnmin := 100000; sgnmax := 0;
        for chi in Irr(G) do
          d := Degree(chi);
          tot := tot + d^2;
          if chi[p] = d then triv := triv + d^2;
          elif chi[p] = -d then sgn := sgn + d^2;
            if d < sgnmin then sgnmin := d; fi;
            if d > sgnmax then sgnmax := d; fi;
          else Assert(1, false);   # z must act as +-1 on every irrep
          fi;
        od;
        Assert(1, tot = 32);
        Assert(1, triv = 16);
        Assert(1, sgn = 16);
        Assert(1, sgnmin >= 1 and sgnmax <= 4);
      fi;
    fi;
  od;
od;
Print("REALIZATIONS=", n, "\n");
Assert(1, n = 7);
'''
open("/tmp/g.g","w").write(gapsrc)
out = gap.eval('Read("/tmp/g.g");')
print("RESULT: " + __import__("json").dumps({"out": out[:4000]}))
