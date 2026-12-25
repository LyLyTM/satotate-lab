"""Exact vertical Sato-Tate census for elliptic curves y^2 = x^3 + A x + B.

Only the abstract of arXiv:2612.40794 was read.  This module does not
reproduce the paper's conjectures or theorems; it formalises the
unweighted finite census itself:

* ``a_p = p + 1 - #E(F_p) = -sum_x chi(x^3 + A x + B)`` exactly, for
  primes ``p >= 5`` of good reduction (``4A^3 + 27B^2 != 0 mod p``);
* the complete residue census over all ``(A, B) in F_p^2``;
* height families (box / naive height / sixth-power-free deduplication)
  counted exactly, with rational (``Fraction``) moments, tail
  asymmetry ``P(t > u) - P(t < -u)`` for ``t = a_p / (2 sqrt(p))``
  decided by comparing ``a_p^2`` with ``4 p u^2`` -- no floats in any
  census decision;
* the classical Sato-Tate law and the paper's universal shape
  ``Psi(t) = -(8/(3 pi)) (1 - t^2)^(3/2)`` as float reference curves.

Root numbers are not computed anywhere in this lab.
"""

from collections import Counter
from fractions import Fraction
import math


def primes_upto(n):
    """All primes <= n by a plain sieve."""
    if n < 2:
        return []
    sieve = [True] * (n + 1)
    sieve[0] = sieve[1] = False
    for i in range(2, int(n ** 0.5) + 1):
        if sieve[i]:
            for j in range(i * i, n + 1, i):
                sieve[j] = False
    return [i for i, ok in enumerate(sieve) if ok]


def legendre_table(p):
    """chi[v] = Legendre symbol (v|p) for v in 0..p-1, values in {-1,0,1}."""
    chi = [0] * p
    for y in range(1, p):
        chi[(y * y) % p] = 1
    for v in range(1, p):
        if chi[v] == 0:
            chi[v] = -1
    return chi


def is_good(A, B, p):
    """Good reduction at p >= 5: discriminant factor nonzero mod p."""
    return (4 * A ** 3 + 27 * B * B) % p != 0


def ap(A, B, p, chi=None):
    """a_p of y^2 = x^3 + A x + B over F_p, exact integer.

    Defined by the character sum even at singular parameters, where it
    takes values in {-1, 0, 1}; callers decide whether to exclude them.
    """
    if chi is None:
        chi = legendre_table(p)
    A %= p
    B %= p
    return -sum(chi[(x * x * x + A * x + B) % p] for x in range(p))


def complete_census(p):
    """Distribution (Counter a_p -> count) over all good (A, B) in F_p^2."""
    chi = legendre_table(p)
    x3 = [(x * x * x) % p for x in range(p)]
    dist = Counter()
    for A in range(p):
        base = [(x3[x] + A * x) % p for x in range(p)]
        disc_a = (4 * A ** 3) % p
        for B in range(p):
            if (disc_a + 27 * B * B) % p == 0:
                continue
            dist[-sum(chi[(v + B) % p] for v in base)] += 1
    return dist


def singular_census(p):
    """Distribution of the character sum over the singular (A, B) in F_p^2."""
    chi = legendre_table(p)
    dist = Counter()
    for A in range(p):
        for B in range(p):
            if (4 * A ** 3 + 27 * B * B) % p == 0:
                dist[ap(A, B, p, chi)] += 1
    return dist


def box_curves(H):
    """All (A, B) with |A| <= H, |B| <= H (including singular pairs)."""
    return [(A, B) for A in range(-H, H + 1) for B in range(-H, H + 1)]


def naive_curves(X):
    """All (A, B) with naive height max(|A|^3, |B|^2) <= X."""
    out = []
    A = 0
    while A ** 3 <= X:
        for a in ((0,) if A == 0 else (A, -A)):
            B = 0
            while B * B <= X:
                for b in ((0,) if B == 0 else (B, -B)):
                    out.append((a, b))
                B += 1
        A += 1
    return out


def is_sixth_power_free(A, B):
    """No d > 1 with d^4 | A and d^6 | B (minimal-model representatives)."""
    if A == 0 and B == 0:
        return False
    d = 2
    while d ** 4 <= abs(A) or d ** 6 <= abs(B):
        if A % (d ** 4) == 0 and B % (d ** 6) == 0:
            return False
        d += 1
    return True


def dedup_curves(curves):
    return [(A, B) for (A, B) in curves if is_sixth_power_free(A, B)]


def family_dist(curves, p):
    """Exact a_p distribution of a finite family at prime p (good only)."""
    chi = legendre_table(p)
    x3 = [(x * x * x) % p for x in range(p)]
    dist = Counter()
    for A, B in curves:
        if not is_good(A, B, p):
            continue
        a, b = A % p, B % p
        dist[-sum(chi[(x3[x] + a * x + b) % p] for x in range(p))] += 1
    return dist


def total(dist):
    return sum(dist.values())


def moment(dist, k):
    """Exact E[a_p^k] as a Fraction."""
    return Fraction(sum((a ** k) * c for a, c in dist.items()), total(dist))


def mean_t(dist, p):
    """E[a_p] / (2 sqrt(p)) as a float (the murmuration-scale mean)."""
    return float(moment(dist, 1)) / (2.0 * math.sqrt(p))


def asymmetry_at(dist, p, u):
    """Exact P(t > u) - P(t < -u) for rational u >= 0, t = a_p/(2 sqrt p).

    t > u iff a_p > 0 and a_p^2 > 4 p u^2; decided with Fractions only.
    """
    u = Fraction(u)
    thresh = 4 * p * u * u
    pos = sum(c for a, c in dist.items() if a > 0 and a * a > thresh)
    neg = sum(c for a, c in dist.items() if a < 0 and a * a > thresh)
    return Fraction(pos - neg, total(dist))


def asymmetry_int(dist):
    """Exact {k: P(a_p > k) - P(a_p < -k)} for integer k >= 0."""
    n = total(dist)
    kmax = max(abs(a) for a in dist)
    return {
        k: Fraction(
            sum(c for a, c in dist.items() if a > k)
            - sum(c for a, c in dist.items() if a < -k),
            n,
        )
        for k in range(kmax + 1)
    }


def bin_counts(dist, p, edges):
    """Exact counts of t = a_p/(2 sqrt p) in bins [edges[i], edges[i+1]).

    Edges are Fractions; membership is decided by comparing a_p^2 with
    4 p edge^2 and the sign of a_p.  The last bin also absorbs t = 1.
    """
    edges = [Fraction(e) for e in edges]
    counts = [0] * (len(edges) - 1)
    for a, c in dist.items():
        # position of t relative to each edge, exactly
        idx = None
        for i in range(len(edges) - 1):
            lo, hi = edges[i], edges[i + 1]
            ge_lo = _t_ge(a, p, lo)
            lt_hi = not _t_ge(a, p, hi) or (i == len(edges) - 2 and _t_eq(a, p, hi))
            if ge_lo and lt_hi:
                idx = i
                break
        if idx is None:
            raise ValueError("t outside bin edges")
        counts[idx] += c
    return counts


def _t_ge(a, p, u):
    """t = a/(2 sqrt p) >= u, exact for rational u."""
    if u <= 0:
        if a >= 0:
            return True
        return Fraction(a * a) <= 4 * p * u * u
    if a < 0:
        return False
    return Fraction(a * a) >= 4 * p * u * u


def _t_eq(a, p, u):
    if (a > 0) != (u > 0) and a != 0 and u != 0:
        return False
    return Fraction(a * a) == 4 * p * u * u


def twist(A, B, d):
    """Quadratic twist parameters (d^2 A, d^3 B); a_p multiplies by chi(d)."""
    return (d * d * A, d ** 3 * B)


def st_cdf(t):
    """Classical Sato-Tate CDF, density (2/pi) sqrt(1-t^2) on [-1, 1]."""
    t = max(-1.0, min(1.0, t))
    return 0.5 + (t * math.sqrt(1.0 - t * t) + math.asin(t)) / math.pi


def st_moment(k):
    """E[t^k] under Sato-Tate: 0 for odd k, Catalan_{k/2} / 4^{k/2} else."""
    if k % 2:
        return Fraction(0)
    m = k // 2
    catalan = Fraction(math.comb(2 * m, m), m + 1)
    return catalan / (4 ** m)


def psi(t):
    """The paper's universal shape -(8/(3 pi)) (1-t^2)^(3/2), |t| <= 1."""
    if abs(t) >= 1.0:
        return 0.0
    return -(8.0 / (3.0 * math.pi)) * (1.0 - t * t) ** 1.5


def ks_distance(dist, p):
    """KS distance (float) between the census t-values and Sato-Tate."""
    n = total(dist)
    ks = 0.0
    seen = 0
    for a in sorted(dist):
        seen += dist[a]
        ks = max(ks, abs(seen / n - st_cdf(a / (2.0 * math.sqrt(p)))))
    return ks
