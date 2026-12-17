
# Exhaustive check over all 51 groups Gamma of order 32, every central involution z:
#   (a) each irreducible character value at z is +-chi(1);
#   (b) sum of chi(1)^2 over characters with chi(z) = -chi(1) equals |Gamma|/2 = 16;
#   (c) every degree-4 character with chi(z) = -4 is self-dual: its
#       Frobenius-Schur indicator nu = (1/|Gamma|) sum_g chi(g^2) is +-1  (nu != 0 <=> V = V^*),
#       equivalently chi is real-valued.
import json
from sage.libs.gap.libgap import libgap
from sage.all import QQ, ZZ

ngroups = int(libgap.NrSmallGroups(32))
assert ngroups == 51
central_pairs = 0
neg_sum_checks = 0
deg4_rows = []
for i in range(1, ngroups+1):
    G = libgap.SmallGroup(32, i)
    ct = G.CharacterTable(); irr = ct.Irr()
    sizes = ct.SizesConjugacyClasses(); orders = ct.OrdersClassRepresentatives()
    ncls = len(sizes)
    pm = [int(x) for x in ct.PowerMap(2)]          # class of g^2
    for j in range(ncls):
        if int(sizes[j]) != 1 or int(orders[j]) != 2:
            continue                                # keep central classes of order-2 elements
        central_pairs += 1
        total = 0
        for k in range(len(irr)):
            d = int(irr[k][0])
            val = QQ(irr[k][j].sage())
            assert val in QQ and (val == d or val == -d), (i, j, k)     # (a)
            if val == -d:
                total += d*d
                if d == 4:
                    nu = sum(ZZ(int(sizes[t])) * QQ(irr[k][pm[t]-1].sage()) for t in range(ncls)) / ZZ(32)
                    real = all(QQ(irr[k][m].sage()) == QQ(libgap.ComplexConjugate(irr[k][m]).sage()) for m in range(ncls))
                    assert real, (i, j, k)                               # chi real-valued
                    assert int(nu) in (1, -1), (i, j, k, int(nu))        # (c) self-dual
                    assert (int(nu) != 0) == real
                    deg4_rows.append((i, j, int(nu)))
        assert total == 16, (i, j, total)                                # (b) = |Gamma|/2
        neg_sum_checks += 1
print("groups of order 32:", ngroups)
print("central-involution (group, class) pairs:", central_pairs, " identity (b) verified for", neg_sum_checks)
print("degree-4 characters with chi(z) = -4  (group, class, FS indicator):")
for r in deg4_rows: print("   ", r)
assert central_pairs == 189 and neg_sum_checks == 189 and len(deg4_rows) == 7
print("RESULT: " + json.dumps({"num_groups": int(ngroups), "central_pairs": int(central_pairs),
    "identity_b_holds": True, "degree4_cases": [[int(a), int(b), int(c)] for a,b,c in deg4_rows],
    "all_degree4_self_dual": True, "all_degree4_real_characters": True}, sort_keys=True))
