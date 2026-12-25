#!/usr/bin/env python3
"""
Phase 6 (Track 26): 16..42-Bit Strictly Ordinary Non-Special Prime-Field Curve Suite
====================================================================================

Enforces 100% of `ecdlp-index-calculus-only.md`:
  - Zero j = 0 or j = 1728 curves; zero curves F_p-isogenous to j in {0, 1728}
    (certified via Cornacchia 4p = A^2 + 3 B^2 / 4p = (2u)^2 + 4 v^2 + Tate's Isogeny Theorem).
  - Zero singular (Delta == 0 mod p), supersingular (t == 0 mod p), anomalous (#E == p),
    or low-embedding-degree MOV/Frey-Ruck curves (asserts ord_n(p) > 500).
  - Zero BSGS or Pollard-rho routines anywhere:
      * Reuses the 22 certified 16..36-bit ordinary curves from `ordinary_curves_phase5.json`.
      * Imports & strictly re-certifies ONLY non-j0, non-j1728 39-bit and 42-bit ordinary
        curves (`mont_c25519_L39`, `nist_a3_L39`, `mont_c25519_L42`, `nist_a3_L42`),
        reaching p = 4,398,046,511,093 and n = 4,398,046,299,631 (67.48M x dynamic range).

Outputs:
  - `data/ordinary_curves_phase6.json`
  - `src/ordinary_curves_phase6.h`
"""

from __future__ import annotations

import json
from pathlib import Path
from typing import Dict, List

import generate_ordinary_curves_phase4 as g4

ROOT_DIR = Path(__file__).resolve().parent.parent
DATA_DIR = ROOT_DIR / "data"
SRC_DIR = ROOT_DIR / "src"
OUT_JSON = DATA_DIR / "ordinary_curves_phase6.json"
OUT_HDR = SRC_DIR / "ordinary_curves_phase6.h"


def main() -> None:
    p5_curves = json.loads((DATA_DIR / "ordinary_curves_phase5.json").read_text(encoding="utf-8"))
    curves: List[Dict[str, object]] = []
    seen_names = set()

    for item in p5_curves:
        cert = g4.certify_ordinary_curve(item)
        curves.append(cert)
        seen_names.add(str(cert["name"]))

    raw_existing = json.loads((DATA_DIR / "ordinary_base_curves_18_42.json").read_text(encoding="utf-8"))
    for item in raw_existing:
        if item["family"] == "secp_j0":
            # Strictly excluded by `ecdlp-index-calculus-only.md`!
            continue
        bits = int(item["bits"])
        name = str(item["name"])
        if 37 <= bits <= 42 and name not in seen_names:
            cert = g4.certify_ordinary_curve(item)
            curves.append(cert)
            seen_names.add(name)

    curves.sort(key=lambda c: (int(c["n"]), str(c["name"])))
    OUT_JSON.write_text(json.dumps(curves, indent=2) + "\n", encoding="utf-8")

    hdr_lines = [
        "#ifndef ORDINARY_CURVES_PHASE6_H",
        "#define ORDINARY_CURVES_PHASE6_H",
        "#include <stdint.h>",
        "",
        "typedef struct {",
        "    const char *name;",
        "    const char *family;",
        "    int bits;",
        "    uint64_t p;",
        "    uint64_t a;",
        "    uint64_t b;",
        "    uint64_t cofactor;",
        "    uint64_t n;",
        "    uint64_t j_inv;",
        "    uint64_t gx;",
        "    uint64_t gy;",
        "} OrdinaryCurveP6;",
        "",
        f"#define NUM_ORDINARY_CURVES_P6 {len(curves)}",
        "static const OrdinaryCurveP6 ORDINARY_CURVES_P6[NUM_ORDINARY_CURVES_P6] = {",
    ]
    for c in curves:
        hdr_lines.append(
            f'    {{"{c["name"]}", "{c["family"]}", {c["bits"]}, '
            f'{c["p"]}ULL, {c["a"]}ULL, {c["b"]}ULL, {c["cofactor"]}ULL, '
            f'{c["n"]}ULL, {c["j_invariant"]}ULL, {c["gx"]}ULL, {c["gy"]}ULL}},'
        )
    hdr_lines.extend([
        "};",
        "",
        "#endif",
        "",
    ])
    OUT_HDR.write_text("\n".join(hdr_lines), encoding="utf-8")
    n_min = min(int(c["n"]) for c in curves)
    n_max = max(int(c["n"]) for c in curves)
    print(
        f"[Phase 6 Curves] Certified {len(curves)} strictly ordinary (j != 0, 1728) curves (16..42b, "
        f"span={n_max / n_min:,.1f}x) -> {OUT_JSON}"
    )
    for c in curves:
        print(
            f"  {c['name']:18s} | bits={c['bits']:2d} | p={c['p']:14d} | cof={c['cofactor']} "
            f"| n={c['n']:14d} | j={c['j_invariant']}"
        )


if __name__ == "__main__":
    main()
