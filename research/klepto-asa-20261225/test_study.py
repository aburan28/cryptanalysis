"""Small independent controls for the synthetic-only study implementation."""

import unittest

from study import Stream, reset_bound, solve_gf2


class StudyControls(unittest.TestCase):
    def test_stream_domain_separation_and_replay(self):
        seed = bytes(range(32))
        self.assertEqual(Stream(seed, "a").take(64), Stream(seed, "a").take(64))
        self.assertNotEqual(Stream(seed, "a").take(64), Stream(seed, "b").take(64))

    def test_full_rank_linear_recovery(self):
        secret = (1 << 255) | (1 << 17) | 1
        equations = [(1 << j, (secret >> j) & 1) for j in range(256)]
        rank, recovered = solve_gf2(list(reversed(equations)))
        self.assertEqual((rank, recovered), (256, secret))
        self.assertEqual(solve_gf2(equations + [(0, 1)]), (256, None))

    def test_reset_bound(self):
        result = reset_bound()
        self.assertEqual(result["urn_distinct_upper_bound"], 116)
        self.assertEqual(result["honest_pair_match_probability_ideal"], 1 / 256)
        self.assertLess(result["honest_false_positive_log2_upper_bound_ideal"], -330)


if __name__ == "__main__":
    unittest.main()
