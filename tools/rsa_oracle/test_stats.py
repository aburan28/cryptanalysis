"""Self-tests for rsaorc_stats (no scipy available; reference values are
closed forms or hand-checked).  Run: python3 tools/rsa_oracle/test_stats.py
"""
import itertools
import math
import os
import random
import sys
import unittest

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import rsaorc_stats as st  # noqa: E402


class TestTails(unittest.TestCase):
    def test_chi2_df2_closed_form(self):
        # df=2: sf(x) = exp(-x/2)
        for x in (0.5, 3.0, 9.0, 40.0):
            p, _ = st.chi2_sf(x, 2)
            self.assertAlmostEqual(p, math.exp(-x / 2), places=12)

    def test_chi2_known_critical_values(self):
        for x, df in ((3.841458820694124, 1), (5.991464547107979, 2),
                      (12.591587243743977, 6)):
            p, _ = st.chi2_sf(x, df)
            self.assertAlmostEqual(p, 0.05, places=9)

    def test_norm_two_sided(self):
        p, _ = st.norm_sf2(1.959963984540054)
        self.assertAlmostEqual(p, 0.05, places=10)
        self.assertAlmostEqual(st.norm_isf2(0.05), 1.959963984540054, places=8)

    def test_deep_tail_is_finite_and_monotone(self):
        a = st.norm_sf2(30.0)[1]
        b = st.norm_sf2(40.0)[1]
        self.assertTrue(b < a < -100)


class TestMannWhitney(unittest.TestCase):
    def test_u_and_theta_small_example(self):
        # x > y in all 9 pairs -> U = 9
        r = st.mann_whitney([4, 5, 6], [1, 2, 3])
        self.assertEqual(r["U"], 9.0)
        self.assertEqual(r["theta"], 1.0)

    def test_ties_half_credit(self):
        r = st.mann_whitney([1, 1], [1, 1])
        self.assertEqual(r["U"], 2.0)
        self.assertEqual(r["p"], 1.0)

    def test_matches_exact_permutation_on_small_case(self):
        rng = random.Random(1)
        x = [rng.gauss(0.8, 1) for _ in range(9)]
        y = [rng.gauss(0.0, 1) for _ in range(9)]
        r = st.mann_whitney(x, y)
        allv = x + y
        n1 = len(x)

        def u_of(idx):
            xs = [allv[i] for i in idx]
            ys = [allv[i] for i in range(len(allv)) if i not in idx]
            return sum((a > b) + 0.5 * (a == b) for a in xs for b in ys)

        mu = n1 * n1 / 2
        u_obs = u_of(set(range(n1)))
        count = tot = 0
        for comb in itertools.combinations(range(len(allv)), n1):
            tot += 1
            if abs(u_of(set(comb)) - mu) >= abs(u_obs - mu) - 1e-12:
                count += 1
        exact = count / tot
        # normal approximation with continuity correction at n=9 is close
        self.assertLess(abs(exact - r["p"]), 0.02)

    def test_null_uniformity_rough(self):
        rng = random.Random(7)
        ps = []
        for _ in range(300):
            x = [rng.random() for _ in range(60)]
            y = [rng.random() for _ in range(60)]
            ps.append(st.mann_whitney(x, y)["p"])
        frac = sum(p < 0.05 for p in ps) / len(ps)
        self.assertLess(abs(frac - 0.05), 0.04)

    def test_shift_detected_and_median_diff_sign(self):
        rng = random.Random(3)
        x = [rng.gauss(10, 1) for _ in range(2000)]
        y = [rng.gauss(0, 1) for _ in range(2000)]
        r = st.mann_whitney(x, y)
        self.assertLess(r["p"], 1e-100)
        self.assertGreater(r["median_diff_ns"], 9)


class TestFriedman(unittest.TestCase):
    def test_perfectly_consistent_ordering(self):
        rows = [[1.0, 2.0, 3.0]] * 10
        r = st.friedman(rows)
        # Q = n (k-1) = 20 for perfect agreement
        self.assertAlmostEqual(r["Q"], 20.0, places=9)
        self.assertAlmostEqual(r["p"], math.exp(-10.0), places=12)

    def test_null_not_rejected(self):
        rng = random.Random(11)
        rows = [[rng.random() for _ in range(5)] for _ in range(400)]
        self.assertGreater(st.friedman(rows)["p"], 0.001)

    def test_all_ties_gives_q_zero(self):
        r = st.friedman([[1.0, 1.0, 1.0]] * 5)
        self.assertEqual(r["Q"], 0.0)
        self.assertEqual(r["p"], 1.0)


class TestPooledPrimary(unittest.TestCase):
    """item 7: detector.pooled_test (delayed classes vs the rest, one Mann-Whitney)."""

    def _raw(self, shift):
        import detector as det
        rng = random.Random(5)
        classes = det.CLASSES
        n = 600
        times = [[int(rng.gauss(30000, 1000) + (shift if c in det.PRIMARY_DELAYED else 0)) for c in classes]
                 for _ in range(n)]
        return {"n": n, "cells": [["planted", c] for c in classes], "times_ns": times}

    def test_null_not_flagged(self):
        import detector as det
        r = det.pooled_test(self._raw(0), "planted")
        self.assertFalse(r["flagged"])
        self.assertEqual((r["n_delayed"], r["n_not"]), (4 * 600, 3 * 600))

    def test_shift_flagged_with_sign(self):
        import detector as det
        r = det.pooled_test(self._raw(300), "planted")
        self.assertTrue(r["flagged"])
        self.assertGreater(r["z"], 0)
        self.assertGreater(r["theta"], 0.5)
        r2 = det.pooled_test(self._raw(-300), "planted")
        self.assertTrue(r2["flagged"])
        self.assertLess(r2["z"], 0)


if __name__ == "__main__":
    unittest.main(verbosity=2)
