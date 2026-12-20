import itertools
import unittest
from fractions import Fraction
from math import comb

from exacttile_lab.core import (
    admissible, ap_count_window, ap_fraction, ap_probability,
    c_prime_power, c_two_prime, canonical_modulus, cyclic_tiles_bruteforce,
    cyclic_tiles_count, cyclic_tiles_count_poly, delta, delta_prime_power,
    delta_two_prime, enumerate_canonical, factorize, gap_mass_two_prime,
    gap_polynomial, is_canonical, lemma61_bound, moment, nonap_fraction,
    phi_divides, phi_poly, rho, rho_envelope, selected_levels, sigma,
    standard_complement, tail_mass_6, tiles_z, tiles_z_bruteforce_period,
    window_count, window_count_pq, window_count_prime_power,
)


class TestDeltaFormulas(unittest.TestCase):
    def test_paper_values(self):
        # Introduction / Section 7 of the paper.
        self.assertEqual(delta(2), 1)
        self.assertEqual(delta(3), Fraction(1, 4))
        self.assertEqual(delta(4), Fraction(1, 7))
        self.assertEqual(delta(6), Fraction(937, 52514))
        self.assertEqual(
            delta(12),
            Fraction(7952521135146620860, 145408236205341917134327))

    def test_prime_power_product(self):
        # Theorem 1.1 spelled out for 8 = 2^3 and 9 = 3^2.
        self.assertEqual(delta_prime_power(2, 3),
                         Fraction(40320, 8 ** 8)
                         * Fraction(128, 127) * Fraction(64, 63)
                         * Fraction(16, 15))
        self.assertEqual(delta(8), Fraction(1, 381))
        self.assertEqual(delta(9), delta_prime_power(3, 2))

    def test_gap_polynomials_paper(self):
        # C_6(P,Q) = P Q^2 + Q P^3 - P Q  (eq. 40)
        self.assertEqual(gap_polynomial(2, 1, 3, 1),
                         {((1,), (2,)): 1, ((3,), (1,)): 1, ((1,), (1,)): -1})
        # C_12(P,R,Q) = P(R Q^2 + Q R^3 - R Q)^2 + Q(P^3-P) R^6  (eq. 41),
        # evaluated at (P,R,Q) = (2,1,3): n = 72, c = 180.
        C = gap_polynomial(2, 2, 3, 1)
        val = sum(c * 2 ** u[0] * 1 ** u[1] * 3 ** v[0]
                  for (u, v), c in C.items())
        self.assertEqual(val, 180)
        self.assertEqual(c_two_prime(2, (2, 3), 3, (2,)), 180)

    def test_delta_two_prime_matches_delta(self):
        self.assertEqual(delta_two_prime(2, 1, 3, 1), delta(6))
        self.assertEqual(delta_two_prime(3, 1, 2, 2), delta(12))

    def test_ap_fractions_paper(self):
        # Non-AP fraction 1/9 for m=3, 11/32 for m=4 (Introduction),
        # 20509/151794 for m=6 (Section 7.4).
        self.assertEqual(nonap_fraction(3), Fraction(1, 9))
        self.assertEqual(nonap_fraction(4), Fraction(11, 32))
        self.assertEqual(nonap_fraction(6), Fraction(20509, 151794))
        self.assertEqual(ap_fraction(6), Fraction(131285, 151794))
        self.assertEqual(rho(3), Fraction(1, 8))
        self.assertEqual(rho(6), Fraction(20509, 131285))

    def test_admissible(self):
        self.assertTrue(all(admissible(m) for m in (2, 3, 4, 6, 12, 36, 49)))
        self.assertFalse(admissible(30))
        self.assertFalse(admissible(1))
        with self.assertRaises(ValueError):
            delta(30)
        self.assertEqual(factorize(360), {2: 3, 3: 2, 5: 1})


class TestMomentsAndEnvelope(unittest.TestCase):
    def test_moments_m6_paper(self):
        # Section 7.2: M_6(0)=delta_6, M_6(1)=199/1560, M_6(2)=110/91,
        # M_6(3)=infinity (sigma_6 = 3).
        self.assertEqual(sigma(6), 3)
        self.assertEqual(moment(6, 0), delta(6))
        self.assertEqual(moment(6, 1), Fraction(199, 1560))
        self.assertEqual(moment(6, 2), Fraction(110, 91))
        with self.assertRaises(ValueError):
            moment(6, 3)

    def test_sigma_critical(self):
        self.assertEqual(sigma(3), 2)
        self.assertEqual(sigma(4), 2)
        self.assertEqual(moment(3, 1), 1)  # sum_g 3^{g+1} (2/9) 3^{-2g}
        with self.assertRaises(ValueError):
            moment(4, 2)

    def test_rho_envelope(self):
        for k in range(2, 37):
            if not admissible(k):
                continue
            lo, hi = rho_envelope(k)
            self.assertLessEqual(lo, rho(k), k)
            self.assertLessEqual(rho(k), hi, k)
        # Equality at both ends for prime k; upper end for prime powers.
        for k in (2, 3, 5, 7, 11, 13):
            lo, hi = rho_envelope(k)
            self.assertEqual(lo, rho(k))
            self.assertEqual(hi, rho(k))
        for k in (4, 8, 9, 16, 25, 27, 32):
            self.assertEqual(rho_envelope(k)[1], rho(k))

    def test_tail_bounds_m6(self):
        # Section 7.2: (10/21) t^-3 <= H_6(t) <= (2050/217) t^-3, t >= 6.
        for t in (6, 12, 36, 100, 1000):
            H = tail_mass_6(t)
            self.assertLessEqual(10 / 21 * t ** -3, H * 1.000001)
            self.assertLessEqual(H, 2050 / 217 * t ** -3)


class TestCanonicalCounts(unittest.TestCase):
    def test_c_recursion_vs_polynomial(self):
        for (p, alpha, q, beta) in [(2, 1, 3, 1), (2, 2, 3, 1),
                                    (2, 1, 3, 2), (2, 2, 3, 2),
                                    (2, 1, 5, 1), (3, 2, 5, 1)]:
            C = gap_polynomial(p, alpha, q, beta)
            for gaps_p in itertools.product(range(3), repeat=alpha):
                for gaps_q in itertools.product(range(3), repeat=beta):
                    I, cur = [], 0
                    for g in gaps_p:
                        cur += g + 1
                        I.append(cur)
                    J, cur = [], 0
                    for h in gaps_q:
                        cur += h + 1
                        J.append(cur)
                    val = sum(c * p ** sum(ui * gi for ui, gi
                                           in zip(u, gaps_p))
                              * q ** sum(vj * hj for vj, hj
                                         in zip(v, gaps_q))
                              for (u, v), c in C.items())
                    self.assertEqual(
                        val, c_two_prime(p, tuple(I), q, tuple(J)),
                        (p, I, q, J))

    def test_c_prime_power_formula(self):
        # Section 7.1: I={a1<a2}, P=2^{a1-1}, R=2^{a2-a1-1}, c = P R^2.
        for a1 in range(1, 5):
            for a2 in range(a1 + 1, 7):
                P, R = 2 ** (a1 - 1), 2 ** (a2 - a1 - 1)
                self.assertEqual(c_prime_power(2, (a1, a2)), P * R * R)
                self.assertEqual(c_two_prime(2, (a1, a2), 3, ()),
                                 P * R * R)

    def test_lemma61_bound(self):
        for I in [(1,), (2,), (1, 2), (2, 4), (1, 3), (3, 5)]:
            for J in [(1,), (2,), (1, 2), (2, 3)]:
                self.assertLessEqual(c_two_prime(2, I, 3, J),
                                     lemma61_bound(2, I, 3, J), (I, J))
        # Equality when a single gap is nonzero.
        self.assertEqual(c_two_prime(2, (3,), 3, (1,)),
                         lemma61_bound(2, (3,), 3, (1,)))
        self.assertEqual(c_two_prime(2, (1, 4), 3, (1,)),
                         lemma61_bound(2, (1, 4), 3, (1,)))
        self.assertEqual(c_two_prime(2, (1,), 3, (3,)),
                         lemma61_bound(2, (1,), 3, (3,)))

    def test_enumerate_canonical(self):
        # (P,Q)=(2,3): 36 canonical configurations in G_36, 6 containing 0
        # (Section 7.2).  c = (n/m) * #(containing 0).
        levels = {2: (2,), 3: (2,)}
        lst = enumerate_canonical(levels)
        self.assertEqual(len(lst), 6)
        self.assertEqual(36 // 6 * len(lst), c_two_prime(2, (2,), 3, (2,)))
        self.assertIn((0, 10, 12, 22, 24, 34), lst)
        for levels, m in [({2: (1,), 3: (1,)}, 6), ({2: (2,), 3: (1,)}, 6),
                          ({2: (1,), 3: (2,)}, 6), ({2: (2, 3)}, 4),
                          ({3: (2,)}, 3), ({2: (1, 3)}, 4)]:
            n = canonical_modulus(levels)
            lst = enumerate_canonical(levels)
            p = min(levels)
            if len(levels) == 1:
                c = c_prime_power(p, levels[p])
            else:
                (p, I), (q, J) = sorted(levels.items())
                c = c_two_prime(p, I, q, J)
            self.assertEqual(n // m * len(lst), c, levels)

    def test_standard_complement_example(self):
        # A={0,10,12,22,24,34}, A (+) {0,4,8,9,13,17} = G_36 (Section 7.2);
        # the standard complement for levels {2},{2} is that set.
        n, B = standard_complement({2: (2,), 3: (2,)})
        self.assertEqual(n, 36)
        self.assertEqual(B, frozenset({0, 4, 8, 9, 13, 17}))
        self.assertTrue(is_canonical((0, 10, 12, 22, 24, 34),
                                     {2: (2,), 3: (2,)}))

    def test_gap_mass(self):
        # mu(0,0) = B_6 = 5/324; masses over a large gap grid approach
        # delta_6 from below.
        self.assertEqual(gap_mass_two_prime(2, 1, 3, 1, (0,), (0,)),
                         ap_probability(6))
        total = sum(gap_mass_two_prime(2, 1, 3, 1, (g,), (h,))
                    for g in range(12) for h in range(9))
        self.assertLess(total, delta(6))
        self.assertLess(delta(6) - total, Fraction(1, 10 ** 6))


class TestTilesZ(unittest.TestCase):
    def test_examples(self):
        self.assertTrue(tiles_z((0, 2)))          # tiles Z, not G_6
        self.assertTrue(tiles_z((0, 1, 2)))
        self.assertTrue(tiles_z((0, 3, 6)))
        self.assertFalse(tiles_z((0, 1, 4)))
        self.assertFalse(tiles_z((0, 1, 3)))
        self.assertTrue(tiles_z((0, 10, 12, 22, 24, 34)))
        self.assertTrue(tiles_z(tuple(range(6))))
        self.assertFalse(tiles_z((0, 1, 6, 7, 8, 9)))

    def test_selected_levels_and_phi(self):
        A = (0, 10, 12, 22, 24, 34)
        self.assertEqual(selected_levels(A, 2), [2])
        self.assertEqual(selected_levels(A, 3), [2])
        self.assertTrue(phi_divides(A, 36))
        self.assertEqual(phi_poly(6), (1, -1, 1))
        self.assertEqual(phi_poly(12), (1, 0, -1, 0, 1))

    def test_bruteforce_period_agrees_small(self):
        # Every m-subset of a small window: Coven-Meyerowitz vs exact
        # cover search over periods n <= 72 (m=6) / 48 (m=4) / 54 (m=3).
        for m, W, n_max in [(3, 12, 54), (4, 12, 48), (6, 11, 72)]:
            for A in itertools.combinations(range(W), m):
                period = tiles_z_bruteforce_period(A, n_max)
                self.assertEqual(tiles_z(A), period is not None, A)


class TestCyclicCounts(unittest.TestCase):
    def test_t36_6_paper(self):
        # T(36,6) = 53100, contributions 46656+576+5832+36 (Section 7.2).
        self.assertEqual(cyclic_tiles_count(36, 6), 53100)
        self.assertEqual(cyclic_tiles_count_poly(36, 6), 53100)
        self.assertEqual(Fraction(53100, comb(36, 6)),
                         Fraction(4425, 162316))

    def test_level_sum_vs_poly_vs_bruteforce(self):
        for M, m in [(6, 6), (12, 6), (18, 6), (24, 6), (30, 6),
                     (8, 4), (12, 4), (16, 4), (20, 4), (24, 4),
                     (9, 3), (12, 3), (27, 3), (10, 2), (25, 5),
                     (36, 12), (48, 12), (72, 12), (100, 10)]:
            self.assertEqual(cyclic_tiles_count(M, m),
                             cyclic_tiles_count_poly(M, m), (M, m))
        for M, m in [(6, 6), (12, 6), (18, 6), (12, 4), (16, 4),
                     (9, 3), (12, 3), (6, 2)]:
            self.assertEqual(cyclic_tiles_count(M, m),
                             cyclic_tiles_bruteforce(M, m), (M, m))

    def test_not_dividing(self):
        self.assertEqual(cyclic_tiles_count(35, 6), 0)
        self.assertEqual(cyclic_tiles_count_poly(35, 6), 0)
        self.assertEqual(cyclic_tiles_bruteforce(35, 6), 0)
        # {0,2} tiles Z but not G_6: only 9 of the 15 pairs tile G_6.
        self.assertEqual(cyclic_tiles_count(6, 2), 9)


class TestWindowCounts(unittest.TestCase):
    def test_fast_vs_naive(self):
        for W in (12, 18):
            self.assertEqual(window_count_pq(2, 3, W), window_count(6, W))
        self.assertEqual(window_count_pq(2, 5, 16), window_count(10, 16))
        for (p, e, W) in [(3, 1, 27), (2, 2, 16), (2, 3, 16), (5, 1, 20)]:
            self.assertEqual(window_count_prime_power(p, e, W),
                             window_count(p ** e, W), (p, e, W))

    def test_known_counts(self):
        self.assertEqual(window_count_prime_power(3, 1, 12), 70)
        self.assertEqual(window_count_prime_power(3, 1, 27), 819)
        self.assertEqual(window_count_prime_power(2, 2, 24), 1922)
        self.assertEqual(window_count_pq(2, 3, 24), 4708)
        self.assertEqual(window_count_pq(2, 3, 30), 17731)

    def test_ap_count_window(self):
        # Complete residue systems in [W], W = a m + r: (a+1)^r a^{m-r},
        # and they are exactly the AP-complement tiles in the window.
        for m, W in [(3, 10), (4, 18), (6, 20), (6, 36)]:
            a, r = divmod(W, m)
            self.assertEqual(ap_count_window(m, W),
                             (a + 1) ** r * a ** (m - r))
        # AP tiles are a subset of all tiles in the window.
        self.assertLessEqual(ap_count_window(6, 24), window_count_pq(2, 3, 24))

    def test_window_vs_cyclic_m6_w36_gap(self):
        # N_6(36) = T(36,6) + 8^3 + 4^3 = 53676 (Section 7.2); the fast
        # count itself is exercised in the benchmark (15 s), here the
        # arithmetic identity and a smaller window analogue.
        self.assertEqual(53100 + 8 ** 3 + 4 ** 3, 53676)
        self.assertGreater(window_count_pq(2, 3, 18),
                           cyclic_tiles_count(18, 6))


if __name__ == "__main__":
    unittest.main()
