"""Benchmark tables for merinowelsh-lab.  Run: python3 -m benchmarks.bench
Pure standard library; exact integer/Fraction arithmetic throughout."""

import itertools
import random
import time
from collections import defaultdict
from fractions import Fraction

from merinowelsh.core import (
    ADB, bowtie, brute_ADB, bundle_paths, census_bridgeless_connected,
    complete, complete_bipartite, contract_edge, cycle, delete_edge,
    expected_degrees, gen_unlabeled, grid, has_bridge, is_connected,
    multigraph_census, pairs, petersen, ratio_AD_B2, subdivided_length_ADB,
    theta, tutte_subset, weighted_ADB, wheel,
)


def table(title):
    print("\n== %s ==" % title)


def main():
    t0 = time.time()

    table("1. Census: unlabelled connected bridgeless simple graphs n<=7")
    rows = census_bridgeless_connected(7)
    by_n = defaultdict(list)
    for r in rows:
        by_n[r[0]].append(r)
    for n in range(3, 8):
        rs = sorted(by_n[n], key=lambda r: r[6])
        print("n=%d count=%d min=%s (%.4f) edges=%s A,D,B=%s  max=%s (%.3f)"
              % (n, len(rs), rs[0][6], float(rs[0][6]), rs[0][2],
                 rs[0][3:6], rs[-1][6], float(rs[-1][6])))
        if len(rs) > 1:
            print("   second min=%s (%.4f) edges=%s"
                  % (rs[1][6], float(rs[1][6]), rs[1][2]))
    print("total=%d  violations AD<B^2: %d  ratio<2: %d  ratio<3/2: %d"
          % (len(rows), sum(1 for r in rows if r[6] < 1),
             sum(1 for r in rows if r[6] < 2),
             sum(1 for r in rows if r[6] < Fraction(3, 2))))

    table("2. Minimum ratio by cyclomatic number m-n+1")
    by_c = defaultdict(list)
    for r in rows:
        by_c[r[1] - r[0] + 1].append(r)
    for c in sorted(by_c):
        rs = sorted(by_c[c], key=lambda r: r[6])
        print("cyclomatic=%d count=%d min=%s (%.4f) at n=%d m=%d"
              % (c, len(rs), rs[0][6], float(rs[0][6]), rs[0][0], rs[0][1]))

    table("3. Families")
    fams = [("K5", complete(5)), ("K6", complete(6)), ("C8", cycle(8)),
            ("C10", cycle(10)), ("W6", wheel(6)), ("W8", wheel(8)),
            ("K3,3", complete_bipartite(3, 3)),
            ("K3,4", complete_bipartite(3, 4)),
            ("Petersen", petersen()), ("grid3x3", grid(3, 3)),
            ("theta(1,2,3)", theta(1, 2, 3)),
            ("theta(3,3,3)", theta(3, 3, 3))]
    for name, (n, e) in fams:
        A, D, B = weighted_ADB(n, tuple(sorted((u, v, 1) for u, v in e)))
        r = Fraction(A * D, B * B)
        print("%-12s n=%d m=%d A=%d D=%d B=%d ratio=%s (%.4f)"
              % (name, n, len(e), A, D, B, r, float(r)))

    table("4. Extremal candidates: K_{2,k} and bowtie (k triangles, one vertex)")
    for k in range(2, 9):
        n, e = complete_bipartite(2, k)
        A, D, B = weighted_ADB(n, tuple(sorted((u, v, 1) for u, v in e)))
        r = Fraction(A * D, B * B)
        print("K2,%d A=%d D=%d B=%d ratio=%s (%.4f)" % (k, A, D, B, r, float(r)))
    for k in range(1, 7):
        n, e = bowtie(k)
        A, D, B = weighted_ADB(n, tuple(sorted((u, v, 1) for u, v in e)))
        r = Fraction(A * D, B * B)
        print("bowtie%d ratio=%s (%.4f)" % (k, r, float(r)))

    table("5. Multigraph census: equality and the (15/14)^ex factor")
    for n, max_mult in [(2, 8), (3, 4), (4, 2)]:
        mrows = multigraph_census(n, max_mult)
        eq = [r for r in mrows if r[5] == 1]
        best_ex = max((float(Fraction(r[4] ** 2, r[2] * r[3])) ** (1.0 / r[6])
                       for r in mrows if r[6]), default=0.0)
        print("n=%d mult<=%d count=%d violations=%d min=%s equality=%d "
              "max (B^2/AD)^(1/ex)=%.4f (15/14=%.4f)"
              % (n, max_mult, len(mrows),
                 sum(1 for r in mrows if r[5] < 1),
                 min(r[5] for r in mrows), len(eq), best_ex, 15 / 14))
        print("   equality mults:", [r[0] for r in eq])

    table("6. Subdivisions of multigraph census (path length L per edge; L=3 is full 2-subdivision)")
    for n0, max_mult in [(3, 3), (4, 2)]:
        prs = pairs(n0)
        census = []
        for mults in itertools.product(range(max_mult + 1), repeat=len(prs)):
            e = []
            for (u, v), mm in zip(prs, mults):
                e += [(u, v)] * mm
            if e and is_connected(n0, e) and not has_bridge(n0, tuple(e)):
                census.append((mults, e))
        for length in (2, 3, 4):
            best = None
            for mults, e in census:
                weighted_ADB.cache_clear()
                A, D, B = subdivided_length_ADB(n0, e, length)
                r = Fraction(A * D, B * B)
                if best is None or r < best[0]:
                    best = (r, mults, A, D, B)
            print("H n=%d mult<=%d count=%d L=%d min ratio=%s (%.4f) mults=%s"
                  % (n0, max_mult, len(census), length, best[0],
                     float(best[0]), best[1]))
    for k in range(2, 7):
        for length in (1, 2, 3):
            n, e = bundle_paths(k, length)
            A, D, B = weighted_ADB(n, tuple(sorted((u, v, 1) for u, v in e)))
            r = Fraction(A * D, B * B)
            print("bundle k=%d pathlen=%d ratio=%s (%.4f)"
                  % (k, length, r, float(r)))

    table("7. Deletion-contraction: stall edges and Cauchy step")
    stall = total = viol = 0
    all_stall = []
    for n, m, e, A, D, B, ratio in rows:
        R = Fraction(B * B, A * D)
        stalls_here = 0
        for i in range(m):
            total += 1
            de = delete_edge(e, i)
            cn, ce = contract_edge(n, e, i)
            A1, D1, B1 = ADB(n, de)
            A2, D2, B2 = ADB(cn, ce)
            assert (A, D, B) == (A1 + A2, D1 + D2, B1 + B2)
            if D1 == 0 or A2 == 0:
                stall += 1
                stalls_here += 1
            elif R > max(Fraction(B1 * B1, A1 * D1),
                         Fraction(B2 * B2, A2 * D2)):
                viol += 1
        if stalls_here == m:
            all_stall.append((n, m, e, ratio))
    print("edges=%d stall=%d (%.1f%%) R>max(R_del,R_con) violations=%d"
          % (total, stall, 100.0 * stall / total, viol))
    print("graphs where every edge stalls: %d" % len(all_stall))
    for n, m, e, ratio in all_stall[:8]:
        print("   n=%d m=%d ratio=%s edges=%s" % (n, m, ratio, e))

    table("8. Expected spanning-tree degrees over census")
    bad = 0
    max_min = None
    le2 = 0
    for n, m, e, A, D, B, ratio in rows:
        ed = expected_degrees(n, e)
        if sum(ed) != 2 * n - 2:
            bad += 1
        if max(ed) <= 2:
            le2 += 1
        if max_min is None or min(ed) > max_min[0]:
            max_min = (min(ed), n, m, ratio)
    print("sum != 2n-2: %d/%d   max expected degree <=2: %d/%d"
          % (bad, len(rows), le2, len(rows)))
    print("largest minimum expected degree: %s at n=%d m=%d ratio=%s"
          % (max_min[0], max_min[1], max_min[2], max_min[3]))
    for r in sorted(rows, key=lambda r: r[6])[:5]:
        print("low ratio %s n=%d m=%d expected degrees=%s"
              % (r[6], r[0], r[1],
                 [str(d) for d in expected_degrees(r[0], r[2])]))

    table("9. Random bridgeless graphs and local search")
    rng = random.Random(7)

    def random_bridgeless(n, m):
        while True:
            e = rng.sample(pairs(n), m)
            if is_connected(n, e) and not has_bridge(n, tuple(e)):
                return e

    for n, m, trials in [(10, 15, 30), (12, 18, 30)]:
        ratios = []
        for _ in range(trials):
            e = random_bridgeless(n, m)
            A, D, B = weighted_ADB(n, tuple(sorted((u, v, 1) for u, v in e)))
            ratios.append(Fraction(A * D, B * B))
        ratios.sort()
        print("random n=%d m=%d trials=%d min=%.4f median=%.4f"
              % (n, m, trials, float(ratios[0]),
                 float(ratios[len(ratios) // 2])))
    for n in (8, 9, 10):
        e = set(complete_bipartite(2, n - 2)[1])

        def wratio(el):
            weighted_ADB.cache_clear()
            A, D, B = weighted_ADB(n, tuple(sorted((u, v, 1) for u, v in el)))
            return Fraction(A * D, B * B)

        best = wratio(sorted(e))
        improved = True
        steps = 0
        while improved and steps < 10:
            improved = False
            steps += 1
            for p in pairs(n):
                e2 = set(e)
                if p in e2:
                    e2.remove(p)
                else:
                    e2.add(p)
                el = sorted(e2)
                if not is_connected(n, el) or has_bridge(n, tuple(el)):
                    continue
                r = wratio(el)
                if r < best:
                    best, e, improved = r, e2, True
        print("local search n=%d from K2,%d: best=%s (%.4f) edges=%s"
              % (n, n - 2, best, float(best), sorted(e)))

    table("10. Cross-checks and ablations")
    rng = random.Random(11)
    bad = 0
    for _ in range(80):
        n = rng.randint(2, 6)
        e = [rng.choice(pairs(n)) for _ in range(rng.randint(0, 8))]
        if rng.random() < 0.3:
            e.append((0, 0))
        if ADB(n, tuple(sorted(e))) != tutte_subset(n, e):
            bad += 1
        if len(e) <= 7 and ADB(n, tuple(sorted(e))) != brute_ADB(n, e):
            bad += 1
    print("deletion-contraction/Kirchhoff vs subset/brute mismatches: %d" % bad)
    print("tree path4 (bridges):", ratio_AD_B2(4, [(0, 1), (1, 2), (2, 3)]))
    print("loop+triangle:", ratio_AD_B2(3, [(0, 0), (0, 1), (1, 2), (0, 2)]))
    print("two disjoint triangles:",
          ratio_AD_B2(6, [(0, 1), (1, 2), (0, 2), (3, 4), (4, 5), (3, 5)]))
    print("triangle+isolated vertex:",
          ratio_AD_B2(4, [(0, 1), (1, 2), (0, 2)]))
    for k in (2, 3, 4):
        print("tree with each edge x%d:" % k,
              ratio_AD_B2(4, [(0, 1), (1, 2), (1, 3)] * k))

    print("\ntotal %.1f s" % (time.time() - t0))


if __name__ == "__main__":
    main()
