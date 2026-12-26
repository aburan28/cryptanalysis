#!/usr/bin/env python3
"""Extended finite census of r-torsion section representatives for m = 2..6.

Uses the group law and canonical representative of gj_section.py.  For each
modulus m and each r in {2,3,4}, the unique r-torsion lift of every P in
E(F_5)[r] is found by exhaustive kernel search, and the closed-point degrees
of its canonical divisor representative are factored.

The point of the extension is that the "degree <= 2" behaviour seen at m <= 4
does not persist: the order-4 lifts reach degree 4 at m=5 and degree 10 at m=6.
"""

import json
import sys
from collections import Counter

import gj_section as g


def run():
    rows = []
    for m in (2, 3, 4, 5, 6):
        for r in (2, 3, 4):
            for P in g.POINTS:
                if not g.mul(r, P).is_inf():
                    continue
                lifts = g.lifts(m, r, P, extended=False)
                assert len(lifts) == 1, (m, r, P, len(lifts))
                u = lifts[0][1]
                degs = g.zero_divisor_degrees(u)
                full = sorted(degs + ([1] if not P.is_inf() else []))
                rows.append({
                    "m": m, "r": r, "P": repr(P), "u": u,
                    "zero_degrees": degs,
                    "representative_max_degree": max(full) if full else 0,
                })
    hist = {}
    for m in (2, 3, 4, 5, 6):
        c = Counter(r["representative_max_degree"] for r in rows if r["m"] == m)
        hist[str(m)] = {str(k): c[k] for k in sorted(c)}
    return {"curve": "y^2 = x^3 - x over F_5",
            "rows": rows,
            "max_degree_histogram": hist}


if __name__ == "__main__":
    out = sys.argv[1] if len(sys.argv) > 1 else "section_large_m_results.json"
    res = run()
    with open(out, "w") as fh:
        json.dump(res, fh, indent=2, sort_keys=True)
        fh.write("\n")
    print(json.dumps(res["max_degree_histogram"], indent=1, sort_keys=True))
