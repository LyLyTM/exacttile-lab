"""Benchmark / exploration tables for exacttile-lab (exact arithmetic).

Run: python3 benchmarks/bench_exacttile.py
"""

import itertools
import math
import random
import sys
import time
from fractions import Fraction
from math import comb
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
sys.set_int_max_str_digits(100000)

from exacttile_lab.core import (  # noqa: E402
    admissible, ap_count_window, ap_fraction, ap_probability,
    c_prime_power, c_two_prime, cyclic_tiles_bruteforce,
    cyclic_tiles_count, cyclic_tiles_count_poly, delta, delta_two_prime,
    enumerate_canonical, factorize, gap_mass_two_prime, gap_polynomial,
    is_canonical, lemma61_bound, moment, nonap_fraction, rho,
    rho_envelope, sigma, tail_mass_6, tiles_z,
    tiles_z_bruteforce_period, window_count, window_count_pq,
    window_count_prime_power,
)


def table(title):
    print(f"\n== {title} ==")


def main():
    t0 = time.time()

    table("1. Paper values reproduced exactly")
    print(f"  delta_2={delta(2)}  delta_3={delta(3)}  delta_4={delta(4)}"
          f"  delta_6={delta(6)}")
    print(f"  delta_12={delta(12)}")
    print(f"  C_6 terms={gap_polynomial(2, 1, 3, 1)}")
    C12 = gap_polynomial(2, 2, 3, 1)
    c = sum(co * 2 ** u[0] * 3 ** v[0] for (u, v), co in C12.items())
    print(f"  C_12(P,R,Q)=(2,1,3): c={c} (paper 180), "
          f"mass 12!*180/72^12={Fraction(math.factorial(12) * 180, 72 ** 12)}")
    print(f"  non-AP fraction: m=3 {nonap_fraction(3)}, m=4 "
          f"{nonap_fraction(4)}, m=6 {nonap_fraction(6)} "
          f"(paper 1/9, 11/32, 20509/151794)")

    table("2. delta_m table (admissible m <= 36)")
    print("   m   delta_m        B_m=m!/m^m     rho_m        nonAP frac"
          "   denom digits")
    for m in range(2, 37):
        if not admissible(m):
            continue
        d = delta(m)
        print(f"  {m:3d}  {float(d):.6e}  {float(ap_probability(m)):.6e}  "
              f"{float(rho(m)):.6e}  {float(nonap_fraction(m)):.6f}    "
              f"{len(str(d.denominator))}")

    table("3. Proposition 6.2 rho envelope: lo <= rho_k <= hi")
    worst = 0.0
    for k in range(2, 49):
        if not admissible(k):
            continue
        lo, hi = rho_envelope(k)
        assert lo <= rho(k) <= hi, k
        if lo > 0:
            worst = max(worst, float(hi / lo))
    print("  holds for all admissible k <= 48; max hi/lo ratio "
          f"{worst:.4f} (at small two-prime k)")
    for k in (6, 10, 12, 14, 15, 21, 36):
        lo, hi = rho_envelope(k)
        print(f"  k={k:3d} lo={float(lo):.6f} rho={float(rho(k)):.6f} "
              f"hi={float(hi):.6f}")

    table("4. c(I,J): Proposition 3.1 recursion vs Theorem 3.2 polynomial; "
          "Lemma 6.1 bound")
    checked = 0
    max_ratio = Fraction(0)
    for (p, alpha, q, beta) in [(2, 1, 3, 1), (2, 2, 3, 1), (2, 1, 3, 2),
                                (2, 2, 3, 2), (2, 3, 3, 1), (2, 1, 5, 1)]:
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
                val = sum(co * p ** sum(ui * gi for ui, gi in zip(u, gaps_p))
                          * q ** sum(vj * hj for vj, hj in zip(v, gaps_q))
                          for (u, v), co in C.items())
                cc = c_two_prime(p, tuple(I), q, tuple(J))
                assert val == cc, (p, I, q, J)
                bound = lemma61_bound(p, tuple(I), q, tuple(J))
                assert cc <= bound
                max_ratio = max(max_ratio, Fraction(bound, cc))
                checked += 1
    print(f"  recursion == polynomial on {checked} level sets; "
          f"Lemma 6.1 bound/c(I,J) max {float(max_ratio):.3f} "
          f"(=1 exactly for single-gap level sets)")

    table("5. Canonical configurations enumerated in Z_n vs c(I,J)")
    for levels, m in [({2: (1,), 3: (1,)}, 6), ({2: (2,), 3: (1,)}, 6),
                      ({2: (1,), 3: (2,)}, 6), ({2: (2,), 3: (2,)}, 6),
                      ({2: (2, 3)}, 4), ({2: (1, 3)}, 4), ({3: (2,)}, 3),
                      ({2: (3,), 3: (1,)}, 6)]:
        lst = enumerate_canonical(levels)
        n = 1
        for p, I in levels.items():
            n *= p ** max(I)
        if len(levels) == 1:
            (p, I), = levels.items()
            c = c_prime_power(p, I)
        else:
            (p, I), (q, J) = sorted(levels.items())
            c = c_two_prime(p, I, q, J)
        assert n // m * len(lst) == c
        print(f"  levels={levels} n={n} c={c} containing 0: {len(lst)}")

    table("6. Cyclic tiles T(M,m): level sum (5) vs Proposition 3.3 "
          "vs exact-cover oracle")
    for M, m in [(6, 2), (9, 3), (12, 4), (16, 4), (12, 6), (18, 6),
                 (24, 6), (30, 6), (36, 12), (72, 12)]:
        a, b = cyclic_tiles_count(M, m), cyclic_tiles_count_poly(M, m)
        assert a == b
        print(f"  T({M},{m})={a}  fraction {a / comb(M, m):.6f}")
    t = time.time()
    brute = cyclic_tiles_bruteforce(36, 6)
    print(f"  T(36,6) oracle (324632 subsets containing 0): {brute} "
          f"in {time.time() - t:.1f}s (paper 53100, 8850 containing 0)")

    table("7. Window counts N_m(W) and P_m(W) -> delta_m")
    N3 = {W: window_count_prime_power(3, 1, W) for W in (9, 27, 81)}
    N4 = {W: window_count_prime_power(2, 2, W) for W in (16, 32, 64)}
    N6 = {W: window_count_pq(2, 3, W) for W in (6, 12, 18, 24, 30, 36)}
    for W in (9, 27, 81):
        N = N3[W]
        print(f"  m=3 W={W:3d} N={N:8d} P={N / comb(W, 3):.6f} "
              f"(delta_3=0.25)")
    for W in (16, 32, 64):
        N = N4[W]
        print(f"  m=4 W={W:3d} N={N:8d} P={N / comb(W, 4):.6f} "
              f"(delta_4={1 / 7:.6f})")
    for W in (12, 18, 24, 30, 36):
        N = N6[W]
        print(f"  m=6 W={W:3d} N={N:8d} P={N / comb(W, 6):.6f} "
              f"(delta_6={float(delta(6)):.6f})")
    print("  N_6(36)=53676 = T(36,6)+8^3+4^3 (paper Section 7.2): "
          f"{53100 + 8 ** 3 + 4 ** 3}")

    table("8. Error terms (Theorems 1.4, 1.5, 5.3)")
    print("  E_m(W)=P_m(W)-delta_m-C(m,2)delta_m/W; "
          "Y_m(W)=W^2 E_m(W)/log W")
    for m, counts, Ws in [(3, N3, (27, 81)), (4, N4, (32, 64))]:
        d = float(delta(m))
        for W in Ws:
            P = counts[W] / comb(W, m)
            E = P - d - comb(m, 2) * d / W
            print(f"  m={m} W={W:3d} P={P:.6f} E={E:+.3e} "
                  f"Y={W * W * E / math.log(W):+.4f}")
    print(f"  Y_3 limit in probability -1/(3 log 3)="
          f"{-1 / (3 * math.log(3)):.4f}, subsequential limits "
          f"[-1/(2 log 3),0]=[{-1 / (2 * math.log(3)):.4f},0]; "
          f"Y_4: -1/(2 log 2)={-1 / (2 * math.log(2)):.4f}, "
          f"[-2/(3 log 2),0]=[{-2 / (3 * math.log(2)):.4f},0]")
    d6 = delta(6)
    for W in (12, 18, 24, 30, 36):
        N = N6[W]
        lhs = abs(N - float(d6) / 720 * W ** 6)
        rhs = 209 / 2184 * W ** 4
        assert lhs <= rhs
        print(f"  m=6 W={W:3d} |N_6(W)-delta_6 W^6/720|={lhs:.1f} "
              f"<= (209/2184)W^4={rhs:.1f}")
    for k, W in [(1, 6), (2, 36)]:
        N = N6[W]
        P = N / comb(W, 6)
        E = P - float(d6) - 15 * float(d6) / W
        print(f"  (6^{k})^2 E_6(6^{k})/delta_6 = "
              f"{W * W * E / float(d6):.2f} (limit 140, Theorem 5.3)")

    table("9. AP-complement fraction in the window vs limit B_m/delta_m")
    for m, counts, Ws in [(3, N3, (27, 81)), (4, N4, (32, 64)),
                          (6, N6, (24, 36))]:
        for W in Ws:
            frac = ap_count_window(m, W) / counts[W]
            print(f"  m={m} W={W:3d} AP fraction={frac:.4f} "
                  f"limit={float(ap_fraction(m)):.4f}")

    table("10. Modulus moments, sigma_m, tail H_6(t)")
    for m in (3, 4, 6, 8, 12):
        ms = [str(moment(m, s)) for s in range(sigma(m))]
        print(f"  m={m:3d} sigma={sigma(m):3d} M_m(s) s<sigma: {ms}")
    for t in (6, 36, 216, 1296):
        H = tail_mass_6(t)
        print(f"  H_6({t})={H:.3e}  H*t^3={H * t ** 3:.3f} "
              f"(bounds 10/21={10 / 21:.3f} .. 2050/217={2050 / 217:.3f})")

    table("11. Where the mass sits: gap (0,0) share of delta_m")
    for (p, alpha, q, beta) in [(2, 1, 3, 1), (2, 2, 3, 1), (2, 1, 3, 2),
                                (2, 2, 3, 2)]:
        m = p ** alpha * q ** beta
        mu00 = gap_mass_two_prime(p, alpha, q, beta,
                                  (0,) * alpha, (0,) * beta)
        print(f"  m={m:3d} mu(gaps=0)=B_m={float(mu00):.3e} "
              f"share of delta_m={float(mu00 / delta(m)):.4f}")
    tot = sum(gap_mass_two_prime(2, 1, 3, 1, (g,), (h,))
              for g in range(8) for h in range(6))
    print(f"  m=6 mass with g<8,h<6: {float(tot / delta(6)):.6f} of delta_6")

    table("12. Random windows at larger W vs delta_m + C(m,2)delta_m/W")
    rng = random.Random(20261220)
    for m, W, trials in [(4, 200, 20000), (6, 300, 20000),
                         (12, 300, 10000)]:
        hits = sum(tiles_z(tuple(sorted(rng.sample(range(W), m))))
                   for _ in range(trials))
        pred = float(delta(m)) * (1 + comb(m, 2) / W)
        print(f"  m={m:3d} W={W} trials={trials} hits={hits} "
              f"rate={hits / trials:.6f} predicted={pred:.6f} "
              f"expected hits={pred * trials:.1f}")

    table("13. m=6 canonical families in Z_36 (Section 7.2, CRT Z4 x Z9)")
    def crt(a, b):
        for x in range(36):
            if x % 4 == a and x % 9 == b:
                return x
        raise AssertionError
    fam1, fam2 = set(), set()
    for r in range(2):
        for s0 in range(3):
            for s1 in range(3):
                A = frozenset(crt(r + 2 * d, (s0 if d == 0 else s1) + 3 * e)
                              for d in range(2) for e in range(3))
                fam1.add(A)
    for s in range(3):
        for r0 in range(2):
            for r1 in range(2):
                for r2 in range(2):
                    rs = (r0, r1, r2)
                    A = frozenset(crt(rs[e] + 2 * d, s + 3 * e)
                                  for d in range(2) for e in range(3))
                    fam2.add(A)
    levels = {2: (2,), 3: (2,)}
    assert all(is_canonical(sorted(A), levels) for A in fam1 | fam2)
    print(f"  family1={len(fam1)} (=PQ^2=18) family2={len(fam2)} "
          f"(=P^3 Q=24) intersection={len(fam1 & fam2)} (=PQ=6) "
          f"union={len(fam1 | fam2)} (=c=36), all canonical")

    table("14. Denominator explosion and gap-polynomial size")
    for (p, alpha, q, beta) in [(2, 1, 3, 1), (2, 2, 3, 1), (2, 1, 3, 2),
                                (2, 3, 3, 1), (2, 2, 3, 2), (2, 3, 3, 2)]:
        m = p ** alpha * q ** beta
        d = delta_two_prime(p, alpha, q, beta)
        C = gap_polynomial(p, alpha, q, beta)
        print(f"  m={m:3d} terms={len(C):5d} delta denom digits="
              f"{len(str(d.denominator)):5d} rho={float(rho(m)):.3e}")

    table("15. Boundary cases")
    print("  W=m+1 window: tiles among the m+1 subsets missing one point")
    for m in (3, 4, 5, 6, 8, 9, 10, 12):
        N = window_count(m, m + 1)
        print(f"    m={m:3d} N_m(m+1)={N} of {m + 1} "
              f"(AP intervals alone give 2)")
    print(f"  {{0,2}} tiles Z: {tiles_z((0, 2))}, smallest period "
          f"{tiles_z_bruteforce_period((0, 2), 12)}, "
          f"T(6,2)={cyclic_tiles_count(6, 2)} of {comb(6, 2)} pairs "
          f"(cyclic != window)")
    print(f"  P_2(W)=1 for all W: N_2(10)={window_count(2, 10)}"
          f"={comb(10, 2)}")

    print(f"\ntotal {time.time() - t0:.1f}s")


if __name__ == "__main__":
    main()
