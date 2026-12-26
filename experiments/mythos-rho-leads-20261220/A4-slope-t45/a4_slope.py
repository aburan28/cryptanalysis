#!/usr/bin/env python3
"""A4: what does the recorded fall-degree staircase already imply about the
per-level slope, and how much extra data would the threshold band need?

Recorded (barrier map, MEASURED): m=2, t=1..11 -> D = 3,4,4,4,4,5,5,5,5,6,6.
Lab's observable: slope 0.125 per unknown bit, i.e. one degree per four levels.
Threshold band at arity m=4, omega'=2: 0.017 .. 0.066 per unknown bit.

Two questions:
  1. Given the staircase, what is the maximum plausible flattening (slope) under
     a monotone, integer, one-step-at-a-time model? I.e. how many consecutive
     levels would have to produce no degree increase to reach the band?
  2. How many additional levels would be needed to distinguish 0.125 from 0.066
     at conventional power?
"""
import json
import math

D = [3, 4, 4, 4, 4, 5, 5, 5, 5, 6, 6]
t = list(range(1, len(D) + 1))


def fit_slope():
    n = len(t)
    mt = sum(t) / n
    md = sum(D) / n
    num = sum((ti - mt) * (di - md) for ti, di in zip(t, D))
    den = sum((ti - mt) ** 2 for ti in t)
    return num / den, md - (num / den) * mt


def main():
    alpha, c = fit_slope()
    steps = D[-1] - D[0]
    span = t[-1] - t[0]
    # levels with no increase, as a run-length view
    runs = []
    cur = D[0]
    run = 1
    for d in D[1:]:
        if d == cur:
            run += 1
        else:
            runs.append((cur, run))
            cur, run = d, 1
    runs.append((cur, run))

    # To reach the band: with the same number of degree steps (3) spread over
    # N levels, slope = 3/N. Threshold 0.066 needs N >= 45; 0.017 needs N >= 176.
    N_needed_066 = steps / 0.066
    N_needed_017 = steps / 0.017

    # Equivalently, holding observed span, the band would require that the same
    # 3 increments be spread over 45+ levels instead of 10.
    sumsq = sum((ti - sum(t) / len(t)) ** 2 for ti in t)
    resid = [di - (alpha * ti + c) for ti, di in zip(t, D)]
    s2 = sum(r * r for r in resid) / (len(t) - 2)
    se_alpha = math.sqrt(s2 / sumsq) if sumsq else float("nan")

    # Power: levels needed so that a true slope of 0.066 is separated from 0.125
    # at 2 sigma, given this per-level residual noise.
    needed = (2 * se_alpha * 2 / (0.125 - 0.066)) ** 2 if se_alpha else None

    out = {
        "staircase_runs": runs,
        "degrees_per_level_ls": round(alpha, 4),
        "ls_standard_error": round(se_alpha, 4) if se_alpha == se_alpha else None,
        "levels_for_0.066_at_3_steps": round(N_needed_066, 1),
        "levels_for_0.017_at_3_steps": round(N_needed_017, 1),
        "observed_span_levels": span,
        "flattening_needed_factor": round(alpha / 0.066, 2),
        "power_note": ("the staircase is integer and monotone; a slope of 0.066 with the same "
                       "three increments requires an order of magnitude more levels, which is "
                       "exactly the 130-380 GB cell regime"),
    }
    print(json.dumps(out))


if __name__ == "__main__":
    main()
