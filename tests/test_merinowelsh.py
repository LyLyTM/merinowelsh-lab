import itertools
import math
import random
import unittest
from fractions import Fraction

from merinowelsh.core import (
    ADB, A_value, B_value, D_value, bowtie, brute_ADB, bundle_paths,
    canonical_simple, census_bridgeless_connected, complete,
    complete_bipartite, cycle, edges_of, expected_degrees, gen_unlabeled,
    has_bridge, is_connected, multigraph_census, pairs, parallel_excess,
    petersen, ratio_AD_B2, subdivided_ADB, theta, tutte_subset, wheel,
    weighted_ADB,
)


class TestFormulas(unittest.TestCase):
    def test_known_values(self):
        self.assertEqual(ADB(3, [(0, 1), (1, 2), (0, 2)]), (6, 2, 3))
        self.assertEqual(ADB(4, cycle(4)[1]), (14, 2, 4))
        self.assertEqual(ADB(4, complete(4)[1]), (24, 24, 16))
        self.assertEqual(ADB(2, [(0, 1), (0, 1)]), (2, 2, 2))
        self.assertEqual(ADB(2, [(0, 1)] * 3), (2, 6, 3))

    def test_bridge_and_loop_ablation(self):
        # A bridge kills D, a loop kills A: both hypotheses load-bearing.
        self.assertEqual(D_value(4, [(0, 1), (1, 2), (2, 3)]), 0)
        self.assertEqual(A_value(3, [(0, 0), (0, 1), (1, 2), (0, 2)]), 0)

    def test_cross_checks_random_small(self):
        rng = random.Random(11)
        for _ in range(80):
            n = rng.randint(2, 6)
            e = [rng.choice(pairs(n)) for _ in range(rng.randint(0, 8))]
            if rng.random() < 0.3:
                e.append((0, 0))
            self.assertEqual(ADB(n, tuple(sorted(e))), tutte_subset(n, e))
            if len(e) <= 7:
                self.assertEqual(ADB(n, tuple(sorted(e))), brute_ADB(n, e))

    def test_complete_graph_formulas(self):
        for n in range(3, 7):
            A, D, B = ADB(n, complete(n)[1])
            self.assertEqual(A, math.factorial(n))
            self.assertEqual(B, n ** (n - 2))

    def test_cycle_formulas(self):
        for n in range(3, 11):
            A, D, B = ADB(n, cycle(n)[1])
            self.assertEqual((A, D, B), (2 ** n - 2, 2, n))

    def test_k2k_formulas(self):
        for k in range(2, 9):
            n, e = complete_bipartite(2, k)
            A, D, B = ADB(n, e)
            self.assertEqual(A, 2 * 3 ** k - 2 ** k)
            self.assertEqual(D, 2 ** k - 2)
            self.assertEqual(B, k * 2 ** (k - 1))

    def test_bowtie_ratio(self):
        for k in range(1, 6):
            n, e = bowtie(k)
            r, A, D, B = ratio_AD_B2(n, e)
            self.assertEqual((A, D, B), (6 ** k, 2 ** k, 3 ** k))
            self.assertEqual(r, Fraction(4, 3) ** k)

    def test_wheel_A_equals_D(self):
        for n in range(4, 9):
            A, D, B = ADB(n, wheel(n)[1])
            self.assertEqual(A, D)


class TestCensus(unittest.TestCase):
    def test_unlabeled_counts(self):
        g = gen_unlabeled(7)
        self.assertEqual([len(g[n]) for n in range(1, 8)],
                         [1, 2, 4, 11, 34, 156, 1044])

    def test_canonical_invariant(self):
        rng = random.Random(5)
        for n in range(3, 8):
            for _ in range(30):
                mask = rng.randrange(1 << len(pairs(n)))
                perm = list(range(n))
                rng.shuffle(perm)
                m2 = 0
                for i, j in edges_of(n, mask):
                    a, b = sorted((perm[i], perm[j]))
                    m2 |= 1 << pairs(n).index((a, b))
                self.assertEqual(canonical_simple(n, mask),
                                 canonical_simple(n, m2))

    def test_census_min_ratio(self):
        rows = census_bridgeless_connected(7)
        self.assertEqual(len(rows), 577)
        self.assertTrue(all(r[6] >= 1 for r in rows))
        by_n = {}
        for r in rows:
            by_n.setdefault(r[0], []).append(r)
        self.assertEqual([len(by_n[n]) for n in range(3, 8)],
                         [1, 3, 11, 60, 502])
        mins = [min(r[6] for r in by_n[n]) for n in range(3, 8)]
        self.assertEqual(mins, [Fraction(4, 3), Fraction(27, 16),
                                Fraction(16, 9), Fraction(511, 256),
                                Fraction(681, 320)])
        # Global minimum is the triangle; only 7 graphs have ratio < 2.
        self.assertEqual(min(r[6] for r in rows), Fraction(4, 3))
        self.assertEqual(sum(1 for r in rows if r[6] < 2), 7)
        self.assertEqual(sum(1 for r in rows if r[6] < Fraction(3, 2)), 1)

    def test_multigraph_census_equality_doubled_trees(self):
        for n, max_mult in [(2, 8), (3, 4), (4, 2)]:
            rows = multigraph_census(n, max_mult)
            self.assertTrue(all(r[5] >= 1 for r in rows))
            for mults, e, A, D, B, r, ex in rows:
                if r == 1:
                    # Equality exactly for doubled trees.
                    self.assertTrue(all(mm in (0, 2) for mm in mults))
                    support = [pairs(n)[i] for i, mm in enumerate(mults)
                               if mm]
                    self.assertEqual(len(support), n - 1)
                    self.assertTrue(is_connected(n, support))
            # (B^2/(AD))^(1/ex) never exceeds 1 in census, far below 15/14.
            for mults, e, A, D, B, r, ex in rows:
                if ex:
                    self.assertLessEqual(Fraction(B * B, A * D), 1)


class TestSubdivision(unittest.TestCase):
    def test_weighted_vs_explicit(self):
        rng = random.Random(3)
        for _ in range(50):
            n = rng.randint(2, 5)
            e = [rng.choice(pairs(n)) for _ in range(rng.randint(0, 6))]
            for times in (0, 1, 2):
                # explicit subdivision
                nn, ee = n, list(e)
                for _ in range(times):
                    out, nxt = [], nn
                    for u, v in ee:
                        out.append((min(u, nxt), max(u, nxt)))
                        out.append((min(nxt, v), max(nxt, v)))
                        nxt += 1
                    nn, ee = nxt, sorted(out)
                if len(ee) > 18:
                    continue
                self.assertEqual(subdivided_ADB(n, e, times),
                                 tutte_subset(nn, ee))

    def test_D_subdivision_invariant(self):
        for n, e in [complete(4), theta(1, 2, 3), wheel(6),
                     (3, [(0, 1), (0, 1), (1, 2), (1, 2), (0, 2), (0, 2)])]:
            d0 = D_value(n, tuple(sorted(e)))
            for times in (1, 2):
                self.assertEqual(subdivided_ADB(n, e, times)[1], d0)

    def test_bundle_paths(self):
        # k=2, length1: double edge, equality. length2: C4.
        self.assertEqual(ratio_AD_B2(*bundle_paths(2, 1))[0], 1)
        self.assertEqual(ratio_AD_B2(*bundle_paths(2, 2))[0], Fraction(7, 4))
        self.assertEqual(ratio_AD_B2(*bundle_paths(3, 1))[0], Fraction(4, 3))


class TestDeletionContraction(unittest.TestCase):
    def test_stall_and_cauchy(self):
        rows = census_bridgeless_connected(6)
        stall = total = 0
        for n, m, e, A, D, B, ratio in rows:
            R = Fraction(B * B, A * D)
            for i in range(m):
                total += 1
                de = e[:i] + e[i + 1:]
                from merinowelsh.core import contract_edge
                cn, ce = contract_edge(n, e, i)
                A1, D1, B1 = ADB(n, de)
                A2, D2, B2 = ADB(cn, ce)
                self.assertEqual((A, D, B), (A1 + A2, D1 + D2, B1 + B2))
                if D1 == 0 or A2 == 0:
                    stall += 1
                elif A1 * D1 > 0 and A2 * D2 > 0:
                    self.assertLessEqual(
                        R, max(Fraction(B1 * B1, A1 * D1),
                               Fraction(B2 * B2, A2 * D2)))
        self.assertGreater(stall, 0)
        self.assertLess(stall, total)


class TestExpectedDegrees(unittest.TestCase):
    def test_sum_identity(self):
        for n, e in [complete(5), petersen(), complete_bipartite(2, 5),
                     bowtie(3)]:
            ed = expected_degrees(n, e)
            self.assertEqual(sum(ed), 2 * n - 2)

    def test_regular_graph_uniform(self):
        n, e = petersen()
        self.assertTrue(all(d == Fraction(9, 5)
                            for d in expected_degrees(n, e)))


if __name__ == "__main__":
    unittest.main()
