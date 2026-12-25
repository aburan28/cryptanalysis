#!/usr/bin/env python3
"""A2, part 2: what does the splitter cost at scale?

The toy construction finds a curve with B | #E'(F_p) by random search (trials ~ B).
At scale that is p^{1/3} curve-order computations. The only known shortcut is the CM
method: find t with t = p+1 mod B, |t| <= 2 sqrt(p), and 4p - t^2 = D f^2 with small
discriminant D. This script reports the smallest D available for the given p, B,
which is the real cost of the construction and is not charged by the lead.
"""
import json
import math
import sys


def is_square(n):
    if n < 0:
        return None
    r = math.isqrt(n)
    return r if r * r == n else None


def main():
    p = int(sys.argv[1]) if len(sys.argv) > 1 else 10007
    B = int(sys.argv[2]) if len(sys.argv) > 2 else int(round(p ** (1 / 3)))
    Dmax = int(sys.argv[3]) if len(sys.argv) > 3 else 2000
    lim = 2 * math.isqrt(p)

    # t = p + 1 - k*B must lie in the Hasse interval
    k_lo = math.ceil((p + 1 - lim) / B)
    k_hi = math.floor((p + 1 + lim) / B)
    hits = []
    for k in range(k_lo, k_hi + 1):
        t = p + 1 - k * B
        N = 4 * p - t * t
        bestD = None
        for D in range(1, Dmax + 1):
            if is_square(D) is not None:  # D must be squarefree
                continue
            if N % D:
                continue
            f = is_square(N // D)
            if f is not None:
                bestD = D
                break
        if bestD is not None:
            hits.append({"k": k, "t": t, "D": bestD, "f": math.isqrt(N // bestD)})

    ks = k_hi - k_lo + 1
    print(json.dumps({
        "p": p, "B": B, "hasse_interval": lim,
        "k_values_searched": ks,
        "small_D_hits": len(hits),
        "best": min(hits, key=lambda h: h["D"]) if hits else None,
        "random_search_trials_expectation": B,
    }))


if __name__ == "__main__":
    main()
