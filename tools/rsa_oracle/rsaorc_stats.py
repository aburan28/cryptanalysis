"""Pure-Python non-parametric statistics for the RSAORC timing detector.

No numpy/scipy.  Everything here is deterministic and has no randomness.

Provides
  - mann_whitney(x, y)      two-sided Mann-Whitney U, normal approximation with
                            tie correction and continuity correction
  - friedman(rows)          Friedman rank test over blocks (rows) x treatments
  - chi2_sf(x, df)          upper tail of the chi-square distribution
  - norm_sf / norm_isf      standard normal tail and its inverse
  - median, quantile        order statistics

p-values are returned together with log10(p) so that values below the double
underflow limit (about 1e-308) are still comparable.

Scope: local development instrument, loopback test servers only
(see tools/rsa_oracle/README.md).
"""
from __future__ import annotations

import math
from bisect import bisect_left, bisect_right
from collections import Counter

LN10 = math.log(10.0)


# --------------------------------------------------------------------------
# normal and chi-square tails
# --------------------------------------------------------------------------
def _log_erfc(x: float) -> float:
    """natural log of erfc(x) for x >= 0, finite also for large x."""
    v = math.erfc(x)
    if v > 1e-300:
        return math.log(v)
    # asymptotic series: erfc(x) ~ exp(-x^2)/(x sqrt(pi)) * (1 - 1/(2x^2) + 3/(4x^4) - 15/(8x^6))
    x2 = x * x
    series = 1.0 - 1.0 / (2 * x2) + 3.0 / (4 * x2 * x2) - 15.0 / (8 * x2 ** 3)
    return -x2 - math.log(x * math.sqrt(math.pi)) + math.log(series)


def norm_sf2(z: float) -> tuple[float, float]:
    """two-sided normal tail P(|Z|>=|z|) and its log10."""
    a = abs(z)
    if a == 0.0:
        return 1.0, 0.0
    lg = _log_erfc(a / math.sqrt(2.0))
    p = math.exp(lg) if lg > -700 else 0.0
    return p, lg / LN10


def norm_isf2(p: float) -> float:
    """z such that P(|Z|>=z) = p (two-sided), by bisection on erfc."""
    if not 0.0 < p < 1.0:
        raise ValueError("p must be in (0,1)")
    lo, hi = 0.0, 40.0
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if math.erfc(mid / math.sqrt(2.0)) > p:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def _gammaincc_log(a: float, x: float) -> float:
    """natural log of the regularised upper incomplete gamma Q(a, x)."""
    if x <= 0:
        return 0.0
    if x < a + 1.0:
        # series for P(a,x), then Q = 1 - P
        ap, s, term = a, 1.0 / a, 1.0 / a
        for _ in range(100000):
            ap += 1.0
            term *= x / ap
            s += term
            if abs(term) < abs(s) * 1e-16:
                break
        logp = -x + a * math.log(x) - math.lgamma(a) + math.log(s)
        p = math.exp(logp)
        return math.log1p(-p) if p < 1.0 else -745.0
    # continued fraction (modified Lentz) for Q(a,x)
    tiny = 1e-300
    b = x + 1.0 - a
    c = 1.0 / tiny
    d = 1.0 / b
    h = d
    for i in range(1, 100000):
        an = -i * (i - a)
        b += 2.0
        d = an * d + b
        if abs(d) < tiny:
            d = tiny
        c = b + an / c
        if abs(c) < tiny:
            c = tiny
        d = 1.0 / d
        delta = d * c
        h *= delta
        if abs(delta - 1.0) < 1e-16:
            break
    return -x + a * math.log(x) - math.lgamma(a) + math.log(h)


def chi2_sf(x: float, df: int) -> tuple[float, float]:
    """P(chi2_df >= x) and its log10."""
    lg = _gammaincc_log(df / 2.0, x / 2.0)
    p = math.exp(lg) if lg > -700 else 0.0
    return p, lg / LN10


# --------------------------------------------------------------------------
# order statistics
# --------------------------------------------------------------------------
def quantile(sorted_vals, q: float) -> float:
    n = len(sorted_vals)
    if n == 0:
        raise ValueError("empty")
    pos = q * (n - 1)
    lo = int(math.floor(pos))
    hi = min(lo + 1, n - 1)
    return sorted_vals[lo] + (sorted_vals[hi] - sorted_vals[lo]) * (pos - lo)


def median(vals) -> float:
    return quantile(sorted(vals), 0.5)


# --------------------------------------------------------------------------
# Mann-Whitney U
# --------------------------------------------------------------------------
def mann_whitney(x, y) -> dict:
    """Two-sided Mann-Whitney U test, normal approximation.

    U counts pairs (x_i, y_j) with x_i > y_j plus half the ties.  theta = U /
    (n1 n2) is the probability of superiority P(X>Y)+0.5 P(X=Y); theta > 0.5
    means x tends to be larger.  The variance includes the tie correction and
    the statistic a continuity correction of 0.5.  Valid for n1, n2 >= 20.
    """
    n1, n2 = len(x), len(y)
    if n1 < 2 or n2 < 2:
        raise ValueError("need at least 2 samples per group")
    xs, ys = sorted(x), sorted(y)
    u = 0.0
    for v in xs:
        u += bisect_left(ys, v) + 0.5 * (bisect_right(ys, v) - bisect_left(ys, v))
    n = n1 + n2
    tie = 0
    for t in Counter(xs + ys).values():
        if t > 1:
            tie += t ** 3 - t
    var = n1 * n2 / 12.0 * ((n + 1) - tie / (n * (n - 1)))
    mu = n1 * n2 / 2.0
    if var <= 0.0:
        z = 0.0
    else:
        diff = u - mu
        cc = 0.5 if diff > 0 else (-0.5 if diff < 0 else 0.0)
        z = (diff - cc) / math.sqrt(var)
    p, logp10 = norm_sf2(z)
    return {
        "n1": n1, "n2": n2, "U": u, "theta": u / (n1 * n2), "z": z,
        "p": p, "log10_p": logp10,
        "median_diff_ns": median(x) - median(y),
    }


# --------------------------------------------------------------------------
# Friedman test
# --------------------------------------------------------------------------
def _midranks(row):
    order = sorted(range(len(row)), key=row.__getitem__)
    ranks = [0.0] * len(row)
    i = 0
    while i < len(order):
        j = i
        while j + 1 < len(order) and row[order[j + 1]] == row[order[i]]:
            j += 1
        r = 0.5 * (i + j) + 1.0
        for k in range(i, j + 1):
            ranks[order[k]] = r
        i = j + 1
    return ranks


def friedman(rows) -> dict:
    """Friedman test for n blocks (rows) of k treatments, tie-corrected.

    Q = (k-1) sum_j (R_j - n(k+1)/2)^2 / (sum_ij r_ij^2 - n k (k+1)^2/4),
    compared with chi-square on k-1 degrees of freedom.
    """
    n = len(rows)
    k = len(rows[0])
    rsum = [0.0] * k
    sq = 0.0
    for row in rows:
        r = _midranks(row)
        for j in range(k):
            rsum[j] += r[j]
        sq += sum(v * v for v in r)
    centre = n * (k + 1) / 2.0
    num = (k - 1) * sum((rj - centre) ** 2 for rj in rsum)
    den = sq - n * k * (k + 1) ** 2 / 4.0
    q = num / den if den > 0 else 0.0
    p, logp10 = chi2_sf(q, k - 1)
    return {"n_blocks": n, "k": k, "Q": q, "df": k - 1, "p": p, "log10_p": logp10,
            "mean_ranks": [rj / n for rj in rsum]}


# --------------------------------------------------------------------------
# multiple comparison helpers
# --------------------------------------------------------------------------
def bonferroni(p: float, log10_p: float, m: int) -> tuple[float, float]:
    """Bonferroni-adjusted p (capped at 1) and its log10."""
    lg = log10_p + math.log10(m)
    return min(1.0, p * m), min(0.0, lg)
