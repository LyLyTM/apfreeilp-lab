import itertools
import unittest
from fractions import Fraction

from apfreeilp_lab.core import (
    constraint_redundancy,
    count_feasible,
    feasible_total_distribution,
    forced_coordinates,
    greedy_ap_free,
    is_feasible,
    lemma2_survivors,
    lemma4_gap,
    lp_relaxation,
    max_with_fixed,
    progressions,
    proof_case_slack,
    random_greedy_sizes,
    reflection_orbits,
    solve_exact,
    solve_lp_exact,
    solve_weighted,
    table_k,
    ternary_set,
    violations,
)


class TestProgressions(unittest.TestCase):
    def test_counts(self):
        # Number of 3-term progressions in [n] is sum_{d} (n - 2d).
        for n in range(3, 15):
            expect = sum(n - 2 * d for d in range(1, n) if n - 2 * d > 0)
            self.assertEqual(len(progressions(n, 3)), expect)
        self.assertEqual(progressions(5, 3),
                         [(1, 2, 3), (1, 3, 5), (2, 3, 4), (3, 4, 5)])

    def test_feasibility(self):
        self.assertTrue(is_feasible((2, 0, 0, 0, 0, 0, 0, 2)))
        self.assertFalse(is_feasible((1, 1, 1)))
        self.assertFalse(is_feasible((2, 0, 1)))
        self.assertFalse(is_feasible((-1, 0, 0)))
        self.assertEqual(violations((1, 1, 1)), [(1, 2, 3)])


class TestExactTable(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.rows = table_k(3, 24)

    def test_values(self):
        z = [r["Z"] for r in self.rows[2:]]
        a = [r["A"] for r in self.rows[2:]]
        self.assertEqual(z, [2, 4, 4, 4, 4, 4, 5, 5, 6, 6, 7, 8, 8, 8,
                             8, 8, 8, 9, 9, 9, 9, 10])
        self.assertEqual(a, [2, 3, 4, 4, 4, 4, 5, 5, 6, 6, 7, 8, 8, 8,
                             8, 8, 8, 9, 9, 9, 9, 10])

    def test_binary_optimality_from_9(self):
        for r in self.rows:
            if r["n"] >= 9:
                self.assertEqual(r["Z"], r["A"])
                self.assertLess(r["NB"], r["Z"])
                for x in r["optima"]:
                    self.assertTrue(all(v <= 1 for v in x))

    def test_sharpness_at_8(self):
        r = self.rows[7]
        self.assertEqual((r["Z"], r["A"], r["NB"]), (4, 4, 4))
        self.assertIn((2, 0, 0, 0, 0, 0, 0, 2), r["optima"])
        nonbinary = [x for x in r["optima"] if any(v >= 2 for v in x)]
        self.assertEqual(len(nonbinary), 9)
        self.assertEqual(len(r["optima"]), 34)

    def test_nonbinary_gap_grows(self):
        gaps = {r["n"]: r["Z"] - r["NB"] for r in self.rows}
        self.assertEqual([gaps[n] for n in (9, 13, 14, 18, 20, 24)],
                         [1, 3, 3, 2, 3, 4])

    def test_unique_optimum_at_14(self):
        r = self.rows[13]
        self.assertEqual(r["optima"],
                         [(1, 1, 0, 1, 1, 0, 0, 0, 0, 1, 1, 0, 1, 1)])

    def test_optima_feasible_and_complete_small(self):
        # Cross-check the branch-and-bound against brute force over
        # {0,1,2}^n for n <= 9.
        for n in range(3, 10):
            brute = [x for x in itertools.product(range(3), repeat=n)
                      if is_feasible(x)]
            best = max(sum(x) for x in brute)
            optima = sorted(x for x in brute if sum(x) == best)
            value, sols, _ = solve_exact(n)
            self.assertEqual(value, best)
            self.assertEqual(sorted(sols), optima)

    def test_feasible_counts(self):
        self.assertEqual([count_feasible(n) for n in range(3, 11)],
                         [10, 20, 34, 60, 86, 133, 200, 325])
        dist = feasible_total_distribution(9)
        self.assertEqual(dist[5], 4)
        self.assertEqual(sum(dist.values()), 200)


class TestLemmas(unittest.TestCase):
    def test_lemma2_survivors(self):
        self.assertEqual(lemma2_survivors(9, 5), [5])
        self.assertEqual(lemma2_survivors(9, 1), [1, 6, 8])
        self.assertEqual(lemma2_survivors(14, 14), [1, 3, 5, 7, 14])
        # Survivors other than ell form a progression with difference 2
        # (on the side away from the centre), and q <= floor((n+2)/4)
        # for ell in the left half, as Lemma 2 states.
        for n in range(9, 25):
            for ell in range(1, (n + 1) // 2 + 1):
                others = [j for j in lemma2_survivors(n, ell) if j != ell]
                self.assertLessEqual(len(others), (n + 2) // 4)
                if len(others) >= 2:
                    diffs = {b - a for a, b in zip(others, others[1:])}
                    self.assertEqual(diffs, {2})

    def test_lemma2_bound(self):
        # With x_ell = 2 the total is at most 4 when q <= 3 and at most
        # 2 + Z(q) in general (q = number of surviving positions).
        for n in (9, 14, 20):
            for ell in range(1, n + 1):
                q = len([j for j in lemma2_survivors(n, ell) if j != ell])
                value, _ = max_with_fixed(n, {ell: 2})
                if q <= 3:
                    self.assertLessEqual(value, 4)
                else:
                    zq, _, _ = solve_exact(q)
                    self.assertLessEqual(value, 2 + zq)

    def test_lemma3(self):
        for r in range(3, 9):
            z, _, _ = solve_exact(r)
            self.assertLessEqual(z, 4)
        z8, _, _ = solve_exact(8)
        a8, _, _ = solve_exact(8, mode="A")
        self.assertEqual((z8, a8), (4, 4))

    def test_lemma4(self):
        self.assertEqual(lemma4_gap(3), (5, 4, 1))
        self.assertEqual(lemma4_gap(8), (10, 8, 2))
        for q in range(1, 9):
            self.assertGreaterEqual(lemma4_gap(q)[2], 0)

    def test_proof_case_slack(self):
        for n in range(9, 25):
            info = proof_case_slack(n)
            self.assertLess(info["proof_bound"], info["A"])
            self.assertGreaterEqual(info["proof_bound"],
                                    info["NB_exact"])
        self.assertEqual(proof_case_slack(9)["slack_vs_exact"], 0)
        self.assertEqual(proof_case_slack(14)["slack_vs_exact"], 1)


class TestLP(unittest.TestCase):
    def test_simplex_small(self):
        value, x, y = solve_lp_exact([1, 1], [[1, 1], [1, 0]], [1, 1])
        self.assertEqual(value, Fraction(1))
        self.assertEqual(sum(x), value)
        self.assertEqual(sum(y), value)

    def test_lp_values(self):
        for n in range(7, 21):
            value, x, dual = lp_relaxation(n)
            self.assertEqual(value, Fraction(2 * n, 3))
            capped, _, _ = lp_relaxation(n, capped=True)
            self.assertEqual(capped, value)

    def test_lp_small_n(self):
        self.assertEqual(lp_relaxation(4)[0], Fraction(4))
        self.assertEqual(lp_relaxation(4, capped=True)[0], Fraction(3))
        self.assertEqual(lp_relaxation(6)[0], Fraction(4))
        self.assertEqual(lp_relaxation(7)[0], Fraction(14, 3))

    def test_lp_certificates(self):
        for n in (9, 13, 17):
            for capped in (False, True):
                value, x, dual = lp_relaxation(n, capped=capped)
                # Primal feasibility and objective.
                self.assertTrue(all(v >= 0 for v in x))
                if capped:
                    self.assertTrue(all(v <= 1 for v in x))
                for t in progressions(n, 3):
                    self.assertLessEqual(sum(x[p - 1] for p in t), 2)
                self.assertEqual(sum(x), value)
                # Dual feasibility and objective.
                cover = [Fraction(0)] * n
                dual_obj = Fraction(0)
                for label, w in dual:
                    self.assertGreater(w, 0)
                    if label[0] == "cap":
                        cover[label[1] - 1] += w
                        dual_obj += w
                    else:
                        for p in label:
                            cover[p - 1] += w
                        dual_obj += 2 * w
                self.assertTrue(all(c >= 1 for c in cover))
                self.assertEqual(dual_obj, value)


class TestGeneralK(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.rows4 = table_k(4, 22)
        cls.rows5 = table_k(5, 20)

    def test_k4_nonbinary_returns(self):
        by_n = {r["n"]: r for r in self.rows4}
        # All optima binary at n = 17 and 21, but nonbinary optima
        # return at n = 18, 19, 20 and 22: no threshold at 17.
        for n in (17, 21):
            self.assertLess(by_n[n]["NB"], by_n[n]["Z"])
        for n in (18, 19, 20, 22):
            self.assertEqual(by_n[n]["NB"], by_n[n]["Z"])
            self.assertGreater(len(by_n[n]["optima"]),
                               len(by_n[n]["binary_optima"]))

    def test_k4_value_gap(self):
        by_n = {r["n"]: r for r in self.rows4}
        self.assertEqual((by_n[5]["Z"], by_n[5]["A"]), (6, 4))
        self.assertEqual((by_n[11]["Z"], by_n[11]["A"]), (9, 8))
        self.assertEqual(by_n[22]["Z"], by_n[22]["A"])

    def test_k5_value_gap(self):
        by_n = {r["n"]: r for r in self.rows5}
        self.assertEqual((by_n[16]["Z"], by_n[16]["A"]), (16, 13))
        self.assertEqual((by_n[20]["Z"], by_n[20]["A"]), (16, 16))
        self.assertGreater(len(by_n[20]["optima"]),
                           len(by_n[20]["binary_optima"]))

    def test_k_lp_plateau(self):
        self.assertEqual(lp_relaxation(12, k=4)[0], Fraction(9))
        self.assertEqual(lp_relaxation(13, k=4)[0], Fraction(39, 4))
        self.assertEqual(lp_relaxation(20, k=5)[0], Fraction(16))
        self.assertEqual(lp_relaxation(21, k=5)[0], Fraction(84, 5))


class TestStructure(unittest.TestCase):
    def test_forced_coordinates(self):
        f9 = forced_coordinates(9)
        self.assertEqual(f9["always_zero"], [5])
        self.assertEqual(f9["always_positive"], [1, 9])
        f14 = forced_coordinates(14)
        self.assertEqual(f14["count"], 1)
        self.assertEqual(f14["always_zero"], [3, 6, 7, 8, 9, 12])

    def test_reflection_orbits(self):
        self.assertEqual(reflection_orbits(14), (1, 1))
        self.assertEqual(reflection_orbits(20), (1, 0))
        orbits, symmetric = reflection_orbits(19)
        self.assertEqual((orbits, symmetric), (116, 12))

    def test_constraint_redundancy(self):
        base, out = constraint_redundancy(9)
        self.assertEqual(base, 5)
        essential = [t for t, v, e in out if e]
        self.assertEqual(len(essential), 3)
        self.assertTrue(all(t[1] - t[0] == 3 for t in essential))


class TestWeighted(unittest.TestCase):
    def test_endpoint_weights_break_binary_optimality(self):
        n = 12
        w = [Fraction(1)] * n
        w[0] = w[-1] = Fraction(5, 2)
        value, sols = solve_weighted(n, w)
        binary, _ = solve_weighted(n, w, binary=True)
        self.assertEqual(value, Fraction(10))
        self.assertEqual(binary, Fraction(9))
        self.assertTrue(any(any(v >= 2 for v in s) for s in sols))

    def test_reciprocal_weights(self):
        # Reciprocal objective: nonbinary optimum wins at n = 9 and
        # n = 18, binary wins at n = 15.
        for n, nonbinary_wins in ((9, True), (15, False), (18, True)):
            w = [Fraction(1, i) for i in range(1, n + 1)]
            value, _ = solve_weighted(n, w)
            binary, _ = solve_weighted(n, w, binary=True)
            nonbinary, _ = solve_weighted(n, w, nonbinary_only=True)
            self.assertEqual(value, max(binary, nonbinary))
            self.assertEqual(nonbinary > binary, nonbinary_wins)


class TestConstructions(unittest.TestCase):
    def test_greedy_and_ternary(self):
        self.assertEqual(greedy_ap_free(14),
                         [1, 2, 4, 5, 10, 11, 13, 14])
        self.assertEqual(len(ternary_set(27)), 8)
        for n in range(3, 25):
            a, _, _ = solve_exact(n, mode="A")
            self.assertLessEqual(len(greedy_ap_free(n)), a)
            self.assertLessEqual(len(ternary_set(n)), a)
            # Both constructions really are progression-free.
            for s in (greedy_ap_free(n), ternary_set(n)):
                x = tuple(1 if i + 1 in s else 0 for i in range(n))
                self.assertTrue(is_feasible(x))

    def test_random_greedy(self):
        sizes = random_greedy_sizes(20, trials=200, seed=1)
        self.assertEqual(len(sizes), 200)
        self.assertTrue(all(1 <= s <= 9 for s in sizes))


if __name__ == "__main__":
    unittest.main()
