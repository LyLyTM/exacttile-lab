"""Exact small-scale simulation of exact tiling probabilities for
prime-power and two-prime-power cardinalities (arXiv:2612.28014).

A finite set A of integers tiles Z if A (+) B = Z for some B (direct sum).
Choose an m-element subset of a long interval [W] = {0, ..., W-1}
uniformly; P_m(W) is the probability that it tiles Z and
delta_m = lim_{W->inf} P_m(W).  For m with at most two distinct prime
factors the paper proves delta_m exists, is a positive rational, and
computes it: a finite product for prime powers (Theorem 1.1) and a
recursion / gap polynomial for two primes (Theorems 1.2, 3.2).  The
same polynomial counts tiles in finite cyclic groups (Proposition 3.3).

Everything here is exact (integers and Fractions) and uses only the
standard library.  Independent oracles are included so the formulas can
be checked against brute force at small scale:

* Coven-Meyerowitz (T1)/(T2) cyclotomic criteria for "A tiles Z";
* exact-cover search for a periodic complement in Z_n;
* enumeration of canonical configurations in Z_n;
* enumeration of cyclic tiles containing 0 by exact cover;
* Gosper enumeration of all m-subsets of [W] with bitmask selected-level
  tests (window counts N_m(W), including N_6(36) = 53676).
"""

from fractions import Fraction
from functools import lru_cache
from itertools import combinations
from math import comb, factorial, gcd

__all__ = [
    "factorize", "admissible", "ap_probability", "delta_prime_power",
    "gap_polynomial", "delta_two_prime", "delta", "rho", "ap_fraction",
    "nonap_fraction", "sigma", "moment", "rho_envelope",
    "c_prime_power", "c_two_prime", "lemma61_bound",
    "canonical_modulus", "standard_complement", "is_canonical",
    "enumerate_canonical", "selected_levels", "phi_poly", "phi_divides",
    "tiles_z", "tiles_z_bruteforce_period", "cyclic_tiles_count",
    "cyclic_tiles_count_poly", "cyclic_tiles_bruteforce",
    "window_count", "window_count_prime_power", "window_count_pq",
    "ap_count_window", "gap_mass_two_prime", "tail_mass_6",
]


# ----------------------------------------------------------------------
# Cardinalities and the limiting probability delta_m
# ----------------------------------------------------------------------

def factorize(m):
    """Prime factorization of m >= 1 as a dict {prime: exponent}."""
    if m < 1:
        raise ValueError("m must be positive")
    fac = {}
    t = m
    p = 2
    while p * p <= t:
        while t % p == 0:
            fac[p] = fac.get(p, 0) + 1
            t //= p
        p += 1 if p == 2 else 2
    if t > 1:
        fac[t] = fac.get(t, 0) + 1
    return fac


def admissible(m):
    """True iff m >= 2 has at most two distinct prime factors."""
    return m >= 2 and len(factorize(m)) <= 2


def ap_probability(m):
    """B_m = m! / m^m: limiting probability of a complete residue system
    modulo m, i.e. of a tile with an arithmetic-progression complement."""
    return Fraction(factorial(m), m ** m)


def _geom(p, exponent):
    """(1 - p^{-exponent})^{-1} as a Fraction; exponent must be > 0."""
    if exponent <= 0:
        raise ValueError("geometric series diverges")
    return Fraction(p ** exponent, p ** exponent - 1)


def delta_prime_power(p, e):
    """Theorem 1.1: delta_{p^e} = B_m prod_{k=0}^{e-1} (1-p^{p^k-m})^{-1}."""
    m = p ** e
    out = ap_probability(m)
    for k in range(e):
        out *= _geom(p, m - p ** k)
    return out


def _poly_mul(A, B):
    C = {}
    for (u, v), a in A.items():
        for (u2, v2), b in B.items():
            key = (tuple(x + y for x, y in zip(u, u2)),
                   tuple(x + y for x, y in zip(v, v2)))
            C[key] = C.get(key, 0) + a * b
    return {k: c for k, c in C.items() if c}


def _poly_pow(A, n):
    (u0, v0) = next(iter(A))
    out = {(tuple(0 for _ in u0), tuple(0 for _ in v0)): 1}
    for _ in range(n):
        out = _poly_mul(out, A)
    return out


def gap_polynomial(p, alpha, q, beta):
    """Theorem 3.2: C_{alpha,beta}(P_1..P_alpha; Q_1..Q_beta) as a dict
    {(u_tuple, v_tuple): coefficient}.  Evaluated at P_i = p^{g_i},
    Q_j = q^{h_j} (gap lengths g_i, h_j) it counts canonical
    configurations c(I, J) for selected levels with those gaps."""
    D = {}
    zero = (tuple([0] * alpha), tuple([0] * beta))
    D[(alpha + 1, beta + 1)] = {zero: 1}
    for i in range(1, alpha + 1):            # D_{i,beta+1}, eq. (15)
        u = [0] * alpha
        for k in range(i, alpha + 1):
            u[k - 1] = p ** (k - i)
        D[(i, beta + 1)] = {(tuple(u), tuple([0] * beta)): 1}
    for j in range(1, beta + 1):             # D_{alpha+1,j}, eq. (15)
        v = [0] * beta
        for ell in range(j, beta + 1):
            v[ell - 1] = q ** (ell - j)
        D[(alpha + 1, j)] = {(tuple([0] * alpha), tuple(v)): 1}
    for i in range(alpha, 0, -1):
        for j in range(beta, 0, -1):         # eq. (16)
            def shift(P, du, dv, scale, i=i, j=j):
                return {(tuple(u[k] + (du if k == i - 1 else 0)
                               for k in range(alpha)),
                         tuple(v[k] + (dv if k == j - 1 else 0)
                               for k in range(beta))): scale * c
                        for (u, v), c in P.items()}
            out = {}
            for P in (shift(_poly_pow(D[(i + 1, j)], p), 1, 0, 1),
                      shift(_poly_pow(D[(i, j + 1)], q), 0, 1, 1),
                      shift(_poly_pow(D[(i + 1, j + 1)], p * q), 1, 1, -1)):
                for key, c in P.items():
                    out[key] = out.get(key, 0) + c
            D[(i, j)] = {k: c for k, c in out.items() if c}
    return D[(1, 1)]


def _delta_from_poly(p, alpha, q, beta, s=0):
    """B_m * sum_{u,v} a_{u,v} prod (1-p^{u_i+s-m})^{-1} prod (1-q^{v_j+s-m})^{-1}.
    s = 0 gives delta_m (Theorem 1.2); integer s >= 0 gives the modulus
    moment M_m(s) / m^s (Section 5), finite iff s < sigma_m."""
    m = p ** alpha * q ** beta
    total = Fraction(0)
    for (u, v), c in gap_polynomial(p, alpha, q, beta).items():
        term = Fraction(c)
        for ui in u:
            term *= _geom(p, m - ui - s)
        for vj in v:
            term *= _geom(q, m - vj - s)
        total += term
    return ap_probability(m) * total


def delta_two_prime(p, alpha, q, beta):
    """Theorem 1.2: delta_m for m = p^alpha q^beta, p != q primes."""
    return _delta_from_poly(p, alpha, q, beta, s=0)


@lru_cache(maxsize=None)
def delta(m):
    """Exact limiting tiling probability delta_m (admissible m only)."""
    fac = factorize(m)
    if m < 2 or len(fac) > 2:
        raise ValueError("delta_m is computed here only for m >= 2 with "
                         "at most two distinct prime factors")
    if len(fac) == 1:
        (p, e), = fac.items()
        return delta_prime_power(p, e)
    (p, alpha), (q, beta) = sorted(fac.items())
    return delta_two_prime(p, alpha, q, beta)


def rho(m):
    """rho_m = delta_m / B_m - 1: limiting ratio of tiles without an
    arithmetic-progression complement to tiles with one."""
    return delta(m) / ap_probability(m) - 1


def ap_fraction(m):
    """Limiting fraction of m-point tiles with an AP complement."""
    return ap_probability(m) / delta(m)


def nonap_fraction(m):
    """Limiting fraction of m-point tiles without an AP complement."""
    return 1 - ap_fraction(m)


def sigma(m):
    """sigma_m = m - m / P^-(m), P^-(m) the least prime divisor.
    The modulus tail H_m(t) is Theta(t^{-sigma_m}) (Theorem 1.3)."""
    p = min(factorize(m))
    return m - m // p


@lru_cache(maxsize=None)
def moment(m, s):
    """M_m(s) = sum_S n(S)^s mu(S) for integer s with 0 <= s < sigma_m
    (Theorem 1.3: finite iff s < sigma_m, rational for integer s).
    Computed by adding s to each geometric exponent and multiplying
    by m^s (Section 5).  Raises ValueError for s >= sigma_m, where the
    moment diverges even though the formula analytically continues."""
    if s < 0 or s >= sigma(m):
        raise ValueError("moment diverges for s >= sigma_m")
    fac = factorize(m)
    if len(fac) == 1:
        (p, e), = fac.items()
        out = ap_probability(m)
        for k in range(e):
            out *= _geom(p, m - p ** k - s)
        return m ** s * out
    (p, alpha), (q, beta) = sorted(fac.items())
    return m ** s * _delta_from_poly(p, alpha, q, beta, s=s)


def rho_envelope(k):
    """Proposition 6.2: (lower, upper) bounds for rho_k, exact Fractions.
    t_{s,j} = 1 / (s^{k - k/s^j} - 1); lower = sum t, upper = prod(1+t)-1.
    Both bounds coincide for prime k; the upper bound is attained for
    prime powers."""
    lo = Fraction(0)
    hi = Fraction(1)
    for s, alpha in factorize(k).items():
        for j in range(1, alpha + 1):
            t = Fraction(1, s ** (k - k // s ** j) - 1)
            lo += t
            hi *= 1 + t
    return lo, hi - 1


# ----------------------------------------------------------------------
# Canonical configurations: c(I, J), standard complement, enumeration
# ----------------------------------------------------------------------

def c_prime_power(p, I):
    """Eq. (7): c(I) = prod_i (p^{g_i})^{p^{i-1}} for selected levels
    I = (a_1 < ... < a_e), gaps g_i = a_i - a_{i-1} - 1, a_0 = 0."""
    out = 1
    prev = 0
    for i, a in enumerate(I, start=1):
        out *= (p ** (a - prev - 1)) ** (p ** (i - 1))
        prev = a
    return out


def c_two_prime(p, I, q, J):
    """Proposition 3.1 recursion for c(I, J), the number of canonical
    configurations in Z_n, n = p^{max I} q^{max J} (empty level set
    allowed on either side)."""
    @lru_cache(maxsize=None)
    def c(I, J):
        if not I and not J:
            return 1
        Im = tuple(a - 1 for a in I if a > 1)
        Jm = tuple(b - 1 for b in J if b > 1)
        if 1 in I:
            return c(Im, J) ** p
        if 1 in J:
            return c(I, Jm) ** q
        if I and not J:
            return p * c(Im, J)
        if J and not I:
            return q * c(I, Jm)
        return p * c(Im, J) + q * c(I, Jm) - p * q * c(Im, Jm)
    return c(tuple(I), tuple(J))


def lemma61_bound(p, I, q, J):
    """Lemma 6.1 upper bound prod_i P_i^{p^{i-1} q^beta} prod_j
    Q_j^{q^{j-1} p^alpha} for c(I, J); equality when a single gap is
    nonzero (and in the prime-power case)."""
    alpha, beta = len(I), len(J)
    out = 1
    prev = 0
    for i, a in enumerate(I, start=1):
        out *= (p ** (a - prev - 1)) ** (p ** (i - 1) * q ** beta)
        prev = a
    prev = 0
    for j, b in enumerate(J, start=1):
        out *= (q ** (b - prev - 1)) ** (q ** (j - 1) * p ** alpha)
        prev = b
    return out


def canonical_modulus(levels):
    """n(S) = prod_p p^{max I_p} for levels = {prime: tuple of levels}."""
    n = 1
    for p, I in levels.items():
        if I:
            n *= p ** max(I)
    return n


def standard_complement(levels):
    """Eq. (3): the standard common complement B_S subset of Z_{n(S)}.
    Returns (n, frozenset B).  |B| = n / m."""
    n = canonical_modulus(levels)
    B = {0}
    for p, I in levels.items():
        if not I:
            continue
        u = max(I)
        for t in range(1, u + 1):
            if t in I:
                continue
            step = (n // p ** u) * p ** (t - 1)
            B = {x + d * step for x in B for d in range(p)}
    return n, frozenset(B)


def is_canonical(A, levels):
    """True iff the residues of A modulo n(S) are distinct and tile
    Z_{n(S)} with the standard complement B_S."""
    n, B = standard_complement(levels)
    residues = [a % n for a in A]
    if len(set(residues)) != len(residues):
        return False
    sums = {(a + b) % n for a in residues for b in B}
    return len(sums) == n


def enumerate_canonical(levels):
    """All canonical configurations in Z_{n(S)} containing 0, as tuples.
    By translation invariance c(S) = (n/m) * len(this list)."""
    n, B = standard_complement(levels)
    m = 1
    for p, I in levels.items():
        m *= p ** len(I)
    out = []
    for rest in combinations(range(1, n), m - 1):
        A = (0,) + rest
        if is_canonical(A, levels):
            out.append(A)
    return out


# ----------------------------------------------------------------------
# Coven-Meyerowitz criteria and brute-force period search
# ----------------------------------------------------------------------

def selected_levels(A, p, amax=12):
    """Selected p-levels of A: a >= 1 with Phi_{p^a} | A(X), tested by
    the class-count criterion (for each r < p^{a-1} the counts in the
    classes r + d p^{a-1} mod p^a agree for all d).  Only r classes
    that actually occur need checking, and no level with
    p^{a-1} > diameter(A) can be selected."""
    if not A:
        return []
    diameter = max(A) - min(A)
    out = []
    for a in range(1, amax + 1):
        mod, step = p ** a, p ** (a - 1)
        if step > diameter and a > 1:
            break
        cnt = {}
        for x in A:
            cnt[x % mod] = cnt.get(x % mod, 0) + 1
        if all(len({cnt.get(r + d * step, 0) for d in range(p)}) == 1
               for r in {c % step for c in cnt}):
            out.append(a)
    return out


@lru_cache(maxsize=None)
def phi_poly(s):
    """Cyclotomic polynomial Phi_s as a tuple of coefficients (low first),
    from x^s - 1 = prod_{d|s} Phi_d by exact polynomial division."""
    num = [0] * (s + 1)
    num[0] = -1
    num[s] = 1
    for d in range(1, s):
        if s % d:
            continue
        B = phi_poly(d)
        A = num[:]
        quot = [0] * (len(A) - len(B) + 1)
        while len(A) >= len(B) and any(A):
            coef = A[-1] // B[-1]
            pos = len(A) - len(B)
            quot[pos] = coef
            for i in range(len(B)):
                A[pos + i] -= coef * B[i]
            while A and A[-1] == 0:
                A.pop()
        num = quot
        while num and num[-1] == 0:
            num.pop()
    return tuple(num)


def phi_divides(A, s):
    """True iff Phi_s(X) divides the mask A(X) = sum_{a in A} X^a
    (A a set of nonnegative integers; translate first if needed --
    divisibility is unchanged by translation)."""
    P = phi_poly(s)
    deg = len(P) - 1
    if deg == 0:
        return True
    shift = min(A) if A else 0
    arr = [0] * (max(A) - shift + 1) if A else [0]
    for x in A:
        arr[x - shift] += 1
    while len(arr) > deg and any(arr):
        coef = arr[-1]
        pos = len(arr) - 1 - deg
        for i in range(deg + 1):
            arr[pos + i] -= coef * P[i]
        while arr and arr[-1] == 0:
            arr.pop()
    return all(v == 0 for v in arr)


def tiles_z(A):
    """Coven-Meyerowitz: for |A| with at most two distinct prime factors,
    A tiles Z iff (T1) exactly v_p(|A|) selected p-levels for each p
    and (T2) Phi_{p^a q^b} | A(X) for all selected a, b (two primes)."""
    A = tuple(sorted(set(A)))
    m = len(A)
    fac = factorize(m)
    if m < 2 or len(fac) > 2:
        raise ValueError("tiles_z implements Coven-Meyerowitz for "
                         "|A| >= 2 with at most two distinct prime factors")
    sel = {}
    for p, e in fac.items():
        sel[p] = selected_levels(A, p)
        if len(sel[p]) != e:
            return False
    if len(fac) == 2:
        (p, _), (q, _) = sorted(fac.items())
        for a in sel[p]:
            for b in sel[q]:
                if not phi_divides(A, p ** a * q ** b):
                    return False
    return True


def _exact_cover_translates(A_mask, n):
    """True iff translates of the subset A_mask of Z_n partition Z_n."""
    m = A_mask.bit_count()
    if m == 0 or n % m:
        return False
    full = (1 << n) - 1
    rots = []
    for b in range(n):
        rots.append(((A_mask << b) | (A_mask >> (n - b))) & full if b
                    else A_mask)
    # translates covering a given bit x: b in x - A
    elems = [x for x in range(n) if A_mask >> x & 1]

    def search(covered):
        if covered == full:
            return True
        rest = full & ~covered
        x = (rest & -rest).bit_length() - 1
        for a in elems:
            rot = rots[(x - a) % n]
            if not covered & rot and search(covered | rot):
                return True
        return False
    return search(0)


def tiles_z_bruteforce_period(A, n_max):
    """Independent oracle: search for a period n <= n_max (multiple of
    |A|) and an exact cover of Z_n by translates of A.  Returns the
    smallest such n, or None.  (A tile of Z has a periodic complement,
    but no a priori bound on n is assumed here.)"""
    A = tuple(sorted(set(A)))
    m = len(A)
    n = m
    while n <= n_max:
        residues = {a % n for a in A}
        if len(residues) == m:
            mask = sum(1 << r for r in residues)
            if _exact_cover_translates(mask, n):
                return n
        n += m
    return None


# ----------------------------------------------------------------------
# Tiles in finite cyclic groups T(M, m)
# ----------------------------------------------------------------------

def cyclic_tiles_count(M, m):
    """T(M, m) by the level sum (5): sum over selected-level sets S with
    n(S) | M of (M / n(S))^m c(S).  Zero if m does not divide M."""
    if M % m:
        return 0
    fac_m = factorize(m)
    if len(fac_m) > 2:
        raise ValueError("at most two distinct prime factors supported")
    fac_M = factorize(M)
    # choices of level tuple per prime
    choices = []
    for p, alpha in sorted(fac_m.items()):
        b = fac_M.get(p, 0)
        choices.append((p, list(combinations(range(1, b + 1), alpha))))
    total = 0
    if len(choices) == 1:
        (p, opts), = choices
        for I in opts:
            n = p ** max(I)
            total += (M // n) ** m * c_prime_power(p, I)
    else:
        (p, opts_p), (q, opts_q) = choices
        for I in opts_p:
            for J in opts_q:
                n = p ** max(I) * q ** max(J)
                total += (M // n) ** m * c_two_prime(p, I, q, J)
    return total


def _complete_homogeneous(L, zs):
    """H_L(z_0, ..., z_s): complete homogeneous polynomial of degree L."""
    if L < 0:
        return 0
    dp = [0] * (L + 1)
    dp[0] = 1
    for z in zs:
        for t in range(1, L + 1):
            dp[t] += z * dp[t - 1]
    return dp[L]


def cyclic_tiles_count_poly(M, m):
    """T(M, m) by Proposition 3.3 (two primes) and its prime-power
    analogue: T = h^m sum_{u,v} a_{u,v} H_{b-alpha}(p^m, p^{u_1}, ...)
    H_{c-beta}(q^m, q^{v_1}, ...), M = h p^b q^c, (h, pq) = 1."""
    if M % m:
        return 0
    fac_m = factorize(m)
    fac_M = factorize(M)
    if len(fac_m) == 1:
        (p, e), = fac_m.items()
        b = fac_M.get(p, 0)
        h = M // p ** b
        zs = [p ** m] + [p ** (p ** (i - 1)) for i in range(1, e + 1)]
        return h ** m * _complete_homogeneous(b - e, zs)
    (p, alpha), (q, beta) = sorted(fac_m.items())
    b, c = fac_M.get(p, 0), fac_M.get(q, 0)
    h = M // (p ** b * q ** c)
    total = 0
    for (u, v), coeff in gap_polynomial(p, alpha, q, beta).items():
        total += (coeff
                  * _complete_homogeneous(b - alpha,
                                          [p ** m] + [p ** ui for ui in u])
                  * _complete_homogeneous(c - beta,
                                          [q ** m] + [q ** vj for vj in v]))
    return h ** m * total


def cyclic_tiles_bruteforce(M, m):
    """Oracle: enumerate m-subsets of Z_M containing 0, test exact cover
    by translates; T(M, m) = (M/m) * (number containing 0)."""
    if M % m:
        return 0
    count0 = 0
    for rest in combinations(range(1, M), m - 1):
        mask = 1
        for x in rest:
            mask |= 1 << x
        if _exact_cover_translates(mask, M):
            count0 += 1
    return M // m * count0


# ----------------------------------------------------------------------
# Window counts N_m(W) = #{A subset [W] : |A| = m, A tiles Z}
# ----------------------------------------------------------------------

def window_count(m, W):
    """Naive exact count via Coven-Meyerowitz on every m-subset of [W]."""
    return sum(1 for A in combinations(range(W), m) if tiles_z(A))


def _gosper_masks(m, W):
    """All m-element subsets of range(W) as bitmasks (Gosper's hack)."""
    mask = (1 << m) - 1
    limit = 1 << W
    while mask < limit:
        yield mask
        c = mask & -mask
        r = mask + c
        if r == 0:
            return
        mask = (((r ^ mask) // c) >> 2) | r


def _class_masks(W, mod):
    ms = [0] * mod
    for x in range(W):
        ms[x % mod] |= 1 << x
    return ms


def _selected_from_mask(mask, W, p):
    """Selected p-levels of the subset of [W] given by mask, via
    precomputed residue-class masks and popcounts."""
    out = []
    a = 1
    while p ** (a - 1) < 2 * W:
        mod, step = p ** a, p ** (a - 1)
        ms = _class_masks(W, mod)
        if all(len({(mask & ms[r + d * step]).bit_count()
                    for d in range(p)}) == 1 for r in range(step)):
            out.append(a)
        a += 1
    return out


def window_count_prime_power(p, e, W):
    """Fast exact N_{p^e}(W): Gosper enumeration + bitmask selected-level
    test (exactly e selected p-levels iff tile, prime-power case)."""
    m = p ** e
    # precompute class masks once per level
    levels = []
    a = 1
    while p ** (a - 1) < 2 * W:
        levels.append((a, p ** (a - 1), _class_masks(W, p ** a)))
        a += 1
    count = 0
    for mask in _gosper_masks(m, W):
        sel = 0
        for a, step, ms in levels:
            if all(len({(mask & ms[r + d * step]).bit_count()
                        for d in range(p)}) == 1 for r in range(step)):
                sel += 1
                if sel > e:
                    break
        if sel == e:
            count += 1
    return count


def window_count_pq(p, q, W):
    """Fast exact N_{pq}(W) for distinct primes p, q: Gosper enumeration,
    exactly one selected p-level a and one selected q-level b, then the
    canonical exact-cover test modulo n = p^a q^b with B_S (equivalent
    to (T2) given (T1); cross-checked against tiles_z in the tests)."""
    m = p * q
    levels_p, levels_q = [], []
    a = 1
    while p ** (a - 1) < 2 * W:
        levels_p.append((a, p ** (a - 1), _class_masks(W, p ** a)))
        a += 1
    b = 1
    while q ** (b - 1) < 2 * W:
        levels_q.append((b, q ** (b - 1), _class_masks(W, q ** b)))
        b += 1
    comp_cache = {}

    def selected(mask, levels, prime):
        found = -1
        for lev, step, ms in levels:
            if all(len({(mask & ms[r + d * step]).bit_count()
                        for d in range(prime)}) == 1 for r in range(step)):
                if found >= 0:
                    return -2
                found = lev
        return found

    count = 0
    for mask in _gosper_masks(m, W):
        a = selected(mask, levels_p, p)
        if a <= 0:
            continue
        b = selected(mask, levels_q, q)
        if b <= 0:
            continue
        if (a, b) not in comp_cache:
            comp_cache[(a, b)] = standard_complement({p: (a,), q: (b,)})
        n, B = comp_cache[(a, b)]
        rmask = 0
        mm = mask
        distinct = True
        while mm:
            lsb = mm & -mm
            x = lsb.bit_length() - 1
            mm ^= lsb
            bit = 1 << (x % n)
            if rmask & bit:
                distinct = False
                break
            rmask |= bit
        if not distinct:
            continue
        full = (1 << n) - 1
        covered = 0
        ok = True
        for s in B:
            rot = ((rmask << s) | (rmask >> (n - s))) & full if s else rmask
            if covered & rot:
                ok = False
                break
            covered |= rot
        if ok and covered == full:
            count += 1
    return count


def ap_count_window(m, W):
    """Number of complete residue systems modulo m inside [W]:
    (a+1)^r a^{m-r} for W = a m + r (paper, Introduction).  These are
    exactly the tiles in the window with an AP complement."""
    a, r = divmod(W, m)
    return (a + 1) ** r * a ** (m - r)


# ----------------------------------------------------------------------
# Gap masses and tails (m = 6 closed form from Section 7.2)
# ----------------------------------------------------------------------

def gap_mass_two_prime(p, alpha, q, beta, gaps_p, gaps_q):
    """mu(S) = m! c(S) / n(S)^m for the level set with the given gaps,
    as an exact Fraction.  Sum over all gaps is delta_m."""
    I = []
    cur = 0
    for g in gaps_p:
        cur += g + 1
        I.append(cur)
    J = []
    cur = 0
    for h in gaps_q:
        cur += h + 1
        J.append(cur)
    m = p ** alpha * q ** beta
    n = p ** I[-1] * q ** J[-1]
    return Fraction(factorial(m) * c_two_prime(p, tuple(I), q, tuple(J)),
                    n ** m)


def tail_mass_6(t, gmax=400, hmax=400):
    """H_6(t) = sum_{n(S) > t} mu(S) for m = 6, float, from the closed
    form mu(g,h) = 5/324 (2^{-5g}3^{-4h} + 2^{-3g}3^{-5h} - 2^{-5g}3^{-5h})
    with n(S) = 6 * 2^g 3^h (Section 7.2).  Truncation error is far
    below float precision at the default bounds."""
    total = 0.0
    for g in range(gmax + 1):
        for h in range(hmax + 1):
            if 6 * 2 ** g * 3 ** h > t:
                total += (2.0 ** (-5 * g) * 3.0 ** (-4 * h)
                          + 2.0 ** (-3 * g) * 3.0 ** (-5 * h)
                          - 2.0 ** (-5 * g) * 3.0 ** (-5 * h))
    return 5.0 / 324.0 * total
