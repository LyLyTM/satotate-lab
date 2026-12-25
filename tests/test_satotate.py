import math
import unittest
from fractions import Fraction

from satotate.core import (
    ap, asymmetry_at, asymmetry_int, bin_counts, box_curves,
    complete_census, dedup_curves, family_dist, is_good,
    is_sixth_power_free, ks_distance, legendre_table, moment,
    naive_curves, primes_upto, psi, singular_census, st_cdf,
    st_moment, total, twist,
)


class TestAp(unittest.TestCase):
    def test_known_curves(self):
        # y^2 = x^3 - x: a_p = 0 for p = 3 mod 4, else +-2, +-6, +-10...
        self.assertEqual([ap(-1, 0, p) for p in [5, 7, 11, 13, 17, 29]],
                         [-2, 0, 0, 6, 2, -10])
        # y^2 = x^3 + 1: a_p = 0 for p = 2 mod 3
        self.assertEqual([ap(0, 1, p) for p in [5, 7, 11, 13, 19]],
                         [0, -4, 0, 2, 8])
        # y^2 = x^3 - 43x + 166 (rank-1 curve 5077a1-ish parameters)
        self.assertEqual([ap(-43, 166, p) for p in [5, 7, 11, 17, 19, 23, 29]],
                         [-1, 1, -2, -3, 6, -4, 2])

    def test_hasse_bound_census(self):
        for p in [5, 13, 29, 53]:
            d = complete_census(p)
            self.assertTrue(all(a * a <= 4 * p for a in d))

    def test_point_count_definition(self):
        # a_p = p + 1 - #E(F_p) by brute-force point counting
        for p in [5, 7, 11, 13]:
            for A, B in [(0, 1), (-1, 0), (2, 3), (-43, 166)]:
                if not is_good(A, B, p):
                    continue
                pts = 1 + sum(
                    1 for x in range(p) for y in range(p)
                    if (y * y - (x ** 3 + A * x + B)) % p == 0
                )
                self.assertEqual(ap(A, B, p), p + 1 - pts)


class TestCompleteCensus(unittest.TestCase):
    def test_size(self):
        for p in primes_upto(60):
            if p >= 5:
                self.assertEqual(total(complete_census(p)), p * (p - 1))

    def test_exact_symmetry(self):
        for p in [5, 13, 29, 53, 101]:
            d = complete_census(p)
            for a, c in d.items():
                self.assertEqual(d[-a], c)
            self.assertTrue(all(v == 0 for v in asymmetry_int(d).values()))
            self.assertEqual(moment(d, 1), 0)
            self.assertEqual(moment(d, 3), 0)

    def test_moment_formulas(self):
        for p in primes_upto(80):
            if p < 5:
                continue
            d = complete_census(p)
            self.assertEqual(moment(d, 2), Fraction(p * p - 1, p))
            self.assertEqual(moment(d, 4), Fraction(2 * p ** 3 - 3 * p - 1, p))
            self.assertEqual(moment(d, 6),
                             Fraction(5 * p ** 4 - 9 * p * p - 5 * p - 1, p))

    def test_moments_approach_sato_tate_from_below(self):
        for p in [29, 101]:
            d = complete_census(p)
            self.assertLess(moment(d, 2) / (4 * p), st_moment(2))
            self.assertLess(moment(d, 4) / (16 * p * p), st_moment(4))
            self.assertLess(moment(d, 6) / (64 * p ** 3), st_moment(6))

    def test_zero_atom_divisible(self):
        for p in primes_upto(80):
            if p >= 5:
                self.assertEqual(complete_census(p).get(0, 0) % (p - 1), 0)

    def test_bins_sum_and_symmetry(self):
        edges = [Fraction(i, 5) - 1 for i in range(11)]
        for p in [13, 53, 101]:
            d = complete_census(p)
            counts = bin_counts(d, p, edges)
            self.assertEqual(sum(counts), total(d))
            # symmetric except the central pair: half-open bins put the
            # whole a_p = 0 atom into [0, 0.2), none into [-0.2, 0)
            for i in range(10):
                if i not in (4, 5):
                    self.assertEqual(counts[i], counts[9 - i])
            self.assertEqual(counts[5] - counts[4], d.get(0, 0))

    def test_ks_shrinks(self):
        ks = {p: ks_distance(complete_census(p), p) for p in [13, 53, 211]}
        self.assertGreater(ks[13], ks[211])
        self.assertLess(ks[211], 0.03)


class TestTwistsAndFamilies(unittest.TestCase):
    def test_twist_flips_ap(self):
        for p in [13, 29, 37, 53]:
            chi = legendre_table(p)
            for d in range(1, p):
                for A, B in [(0, 1), (2, 3), (-5, 7), (10, -4)]:
                    if is_good(A, B, p):
                        A2, B2 = twist(A, B, d)
                        self.assertEqual(ap(A2, B2, p, chi), chi[d] * ap(A, B, p, chi))

    def test_p3mod4_box_cancels_exactly(self):
        for H in [7, 10, 20]:
            curves = box_curves(H)
            for p in primes_upto(120):
                if p >= 5 and p % 4 == 3:
                    d = family_dist(curves, p)
                    self.assertEqual(moment(d, 1), 0)
                    self.assertEqual(asymmetry_at(d, p, 0), 0)
                    self.assertEqual(asymmetry_at(d, p, Fraction(1, 2)), 0)

    def test_complete_residue_box_is_exact(self):
        for p in [29, 53, 101]:
            d = family_dist(box_curves((p - 1) // 2), p)
            self.assertEqual(d, complete_census(p))

    def test_box_bias_exists_p1mod4(self):
        d = family_dist(box_curves(10), 37)
        self.assertLess(asymmetry_at(d, 37, 0), Fraction(-1, 10))
        self.assertLess(moment(d, 1), 0)

    def test_naive_height_counts(self):
        self.assertEqual(len(naive_curves(1000)), 1323)
        self.assertEqual(len(naive_curves(10000)), 8643)
        self.assertEqual(len(dedup_curves(naive_curves(10000))), 8634)

    def test_sixth_power_free(self):
        self.assertFalse(is_sixth_power_free(0, 0))
        self.assertFalse(is_sixth_power_free(16, 64))
        self.assertFalse(is_sixth_power_free(0, 64))
        self.assertTrue(is_sixth_power_free(16, 63))
        self.assertTrue(is_sixth_power_free(1, 1))
        self.assertTrue(is_sixth_power_free(0, 1))


class TestSpecialLoci(unittest.TestCase):
    def test_cm_lines(self):
        for p in primes_upto(80):
            if p < 5:
                continue
            chi = legendre_table(p)
            if p % 3 == 2:
                self.assertTrue(all(ap(0, B, p, chi) == 0 for B in range(1, p)))
            if p % 4 == 3:
                self.assertTrue(all(ap(A, 0, p, chi) == 0 for A in range(1, p)))

    def test_singular_census(self):
        for p in [13, 29, 101]:
            s = singular_census(p)
            self.assertEqual(total(s), p)
            self.assertEqual(s.get(0, 0), 1)          # the cusp A = B = 0
            self.assertEqual(s.get(1, 0), (p - 1) // 2)
            self.assertEqual(s.get(-1, 0), (p - 1) // 2)


class TestReferenceCurves(unittest.TestCase):
    def test_st_cdf(self):
        self.assertAlmostEqual(st_cdf(-1), 0.0)
        self.assertAlmostEqual(st_cdf(0), 0.5)
        self.assertAlmostEqual(st_cdf(1), 1.0)
        self.assertAlmostEqual(st_cdf(0.5) + st_cdf(-0.5), 1.0)

    def test_st_moments(self):
        self.assertEqual(st_moment(1), 0)
        self.assertEqual(st_moment(2), Fraction(1, 4))
        self.assertEqual(st_moment(4), Fraction(1, 8))
        self.assertEqual(st_moment(6), Fraction(5, 64))

    def test_psi(self):
        self.assertAlmostEqual(psi(0), -8.0 / (3.0 * math.pi))
        self.assertEqual(psi(1), 0.0)
        self.assertEqual(psi(-1), 0.0)
        self.assertAlmostEqual(psi(0.5) / psi(0), (1 - 0.25) ** 1.5)


if __name__ == "__main__":
    unittest.main()
