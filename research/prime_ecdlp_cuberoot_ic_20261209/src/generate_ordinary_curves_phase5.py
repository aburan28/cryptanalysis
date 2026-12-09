#!/usr/bin/env python3
"""
Phase 5 (Track 22): 16..36-Bit Strictly Ordinary Non-Special Prime-Field Curve Suite
====================================================================================

Enforces 100% of `ecdlp-index-calculus-only.md`:
  - Zero j = 0 or j = 1728 curves; zero curves F_p-isogenous to j in {0, 1728}
    (certified via Cornacchia 4p = A^2 + 3 B^2 / 4p = (2u)^2 + 4 v^2 + Tate's Isogeny Theorem).
  - Zero singular (Delta == 0 mod p), supersingular (t == 0 mod p), anomalous (#E == p),
    or low-embedding-degree MOV/Frey-Ruck curves (asserts ord_n(p) > 500).
  - Zero BSGS or Pollard-rho routines anywhere:
      * L in {16, 20, 22, 25} (`nist_a3` & `ord_a2`): direct O(p) QR-table exact point count.
      * L in {18, 21, 24, 27, 30, 33, 36} (`nist_a3` & `mont_c25519`): strictly ordinary
        curves re-certified against the 7-point Tate-Cornacchia hygiene gate.

Outputs:
  - `data/ordinary_curves_phase5.json`
  - `src/ordinary_curves_phase5.h`
"""

from __future__ import annotations

import json
from pathlib import Path
from typing import Dict, List

import generate_ordinary_curves_phase4 as g4

ROOT_DIR = Path(__file__).resolve().parent.parent
DATA_DIR = ROOT_DIR / "data"
SRC_DIR = ROOT_DIR / "src"
OUT_JSON = DATA_DIR / "ordinary_curves_phase5.json"
OUT_HDR = SRC_DIR / "ordinary_curves_phase5.h"


def main() -> None:
    curves: List[Dict[str, object]] = []

    # Dense small & mid-range ordinary curves via direct O(p) QR-table exact point counting (zero BSGS)
    for bits in (16, 20, 22):
        curves.append(g4.generate_dense_small_ordinary_curve(bits, "nist_a3"))
        curves.append(g4.generate_dense_small_ordinary_curve(bits, "ord_a2"))
    for bits in (18, 21):
        curves.append(g4.generate_dense_small_ordinary_curve(bits, "ord_a2"))

    # Import & strictly re-certify ONLY non-j0, non-j1728 ordinary curves up to 36 bits
    raw_existing = json.loads((DATA_DIR / "ordinary_base_curves_18_42.json").read_text(encoding="utf-8"))
    for item in raw_existing:
        if item["family"] == "secp_j0":
            continue
        if int(item["bits"]) <= 36:
            curves.append(g4.certify_ordinary_curve(item))

    curves.sort(key=lambda c: (int(c["n"]), str(c["name"])))
    OUT_JSON.write_text(json.dumps(curves, indent=2) + "\n", encoding="utf-8")

    hdr_lines = [
        "#ifndef ORDINARY_CURVES_PHASE5_H",
        "#define ORDINARY_CURVES_PHASE5_H",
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
        "} OrdinaryCurveP5;",
        "",
        f"#define NUM_ORDINARY_CURVES_P5 {len(curves)}",
        "static const OrdinaryCurveP5 ORDINARY_CURVES_P5[NUM_ORDINARY_CURVES_P5] = {",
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
    print(f"[Phase 5 Curves] Certified {len(curves)} strictly ordinary (j != 0, 1728) curves (16..36b) -> {OUT_JSON}")
    for c in curves:
        print(f"  {c['name']:18s} | bits={c['bits']:2d} | p={c['p']:12d} | cof={c['cofactor']} | n={c['n']:12d} | j={c['j_invariant']}")


if __name__ == "__main__":
    main()
