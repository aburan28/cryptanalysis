#!/usr/bin/env python3
"""Exact quotient-collapse test for generalized-Jacobian kernel dithering.

Model: the normalized generalized Jacobian J_m[O](F_5) of gj_section.py, with
projection pi : J -> E and kernel K = ker(pi) (order 5^(m-1)).

For an atom base A = {A_1,...,A_B} in J, let

    S = { sum_i e_i A_i : e_i in {0,1} }

be the set of subset sums.  For a target R in E choose the lift X = (R,1) and
dither it over the whole kernel:

    dithered success  <=>  exists k in K with X + k in S,
    projected control <=>  R is in pi(S).

Because pi is a homomorphism, pi(X+k) = R for every k, and the set of
projected successes is pi(S) in both cases.  The test checks, for every R and
many atom bases, that the two success indicators agree and that the number of
successful kernel elements equals the number of S-elements over R.

Run: python3 dither_collapse.py [results.json]
"""

import json
import random
import sys
from itertools import product

import gj_section as g


def subset_sums(atoms, m):
    sums = []
    for mask in range(1 << len(atoms)):
        e = (g.O, g.one_series(m))
        for i, a in enumerate(atoms):
            if (mask >> i) & 1:
                e = g.gadd(e, a, m)
        sums.append((mask, e))
    return sums


def project(s):
    return s[0]


def key(e):
    return (e[0], tuple(e[1]))


def run(m, n_atoms, seeds):
    J = g.group_elements(m)
    K = [e for e in J if e[0].is_inf()]
    ident = (g.O, g.one_series(m))
    rows = []
    for seed in seeds:
        rng = random.Random(seed)
        atoms = [rng.choice(J) for _ in range(n_atoms)]
        sums = subset_sums(atoms, m)
        S = set(key(e) for _, e in sums)
        proj = set(project(e) for e in S)
        for R in g.POINTS:
            X = (R, g.one_series(m))
            successful_k = [k for k in K if key(g.gadd(X, k, m)) in S]
            dithered = bool(successful_k)
            projected = R in proj
            fiber_count = len({key(e) for _, e in sums if e[0] == R})
            rows.append({
                "m": m, "seed": seed, "R": repr(R),
                "projected_success": projected,
                "dithered_success": dithered,
                "agree": projected == dithered,
                "successful_k": len(successful_k),
                "S_elements_over_R": fiber_count,
                "kernel_order": len(K),
            })
    return rows


def main():
    out = sys.argv[1] if len(sys.argv) > 1 else "dither_collapse_results.json"
    seeds = list(range(20))
    all_rows = []
    for m in (2, 3, 4):
        for n_atoms in (2, 3, 4):
            all_rows.extend(run(m, n_atoms, seeds))
    bad = [r for r in all_rows if not r["agree"] or r["successful_k"] != r["S_elements_over_R"]]
    summary = {
        "rows": all_rows,
        "cells": len(all_rows),
        "mismatches": len(bad),
        "statement": "for exhaustive kernel dithering, projected and dithered success agree, "
                     "and the number of successful kernel elements equals the S-fiber size",
    }
    with open(out, "w") as fh:
        json.dump(summary, fh, indent=2, sort_keys=True)
        fh.write("\n")
    print("cells", len(all_rows), "mismatches", len(bad))
    for m in (2, 3, 4):
        sub = [r for r in all_rows if r["m"] == m]
        print("m=%d kernel=%d  projected successes=%d/%d  max successful k=%d  max S-fiber=%d"
              % (m, sub[0]["kernel_order"], sum(r["projected_success"] for r in sub), len(sub),
                 max(r["successful_k"] for r in sub), max(r["S_elements_over_R"] for r in sub)))


if __name__ == "__main__":
    main()
