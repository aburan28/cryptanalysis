#!/usr/bin/env python3
"""Coordinate-only prime-field ECDLP evaluator wrapper over `ca-icx qq-prym-relations solve-target`.

Custody rule: `eval_point(E, G, Q, ...)` accepts ONLY public curve parameters `E`,
base generator coordinates `G = (x_G, y_G)`, and target coordinates `Q = (x_Q, y_Q)`.
All decomposition, linear algebra, and discrete-log recovery execute inside Rust
(`suite/src/cryptanalysis/prime_qq_prym_relations.rs`). Challenge scalars exist
strictly in the outer `--self-test` / `--exhaust` harness.
"""
from __future__ import annotations

import argparse
import json
import subprocess
import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[3]
DEFAULT_BIN = REPO_ROOT / "suite" / "target" / "release" / "ca-icx"


def _unpack_curve(E):
    if isinstance(E, dict):
        return int(E["p"]), int(E["a"]), int(E["b"]), int(E.get("order") or E["group_order"])
    p, a, b, order = E
    return int(p), int(a), int(b), int(order)


def solve_point_record(E, G, Q, arm="qq-horner-pseudogcd", degree=3, seed=0x627D95D5A3245177, binary=None):
    p, a, b, order = _unpack_curve(E)
    gx, gy = int(G[0]), int(G[1])
    qx, qy = int(Q[0]), int(Q[1])
    bin_path = Path(binary) if binary else DEFAULT_BIN
    cmd = [
        str(bin_path),
        "--json",
        "qq-prym-relations",
        "solve-target",
        "--p",
        str(p),
        "--a",
        str(a),
        "--b",
        str(b),
        "--gx",
        str(gx),
        "--gy",
        str(gy),
        "--order",
        str(order),
        "--qx",
        str(qx),
        "--qy",
        str(qy),
        "--degree",
        str(int(degree)),
        "--seed",
        str(int(seed)),
        "--arm",
        str(arm),
    ]
    proc = subprocess.run(cmd, cwd=REPO_ROOT, capture_output=True, text=True, check=False)
    if proc.returncode != 0:
        raise RuntimeError(f"ca-icx solve-target failed ({proc.returncode}): {proc.stderr.strip()}")
    payload = json.loads(proc.stdout)
    return payload["result"]


def eval_point(E, G, Q, arm="qq-horner-pseudogcd", degree=3, seed=0x627D95D5A3245177, binary=None):
    rec = solve_point_record(E, G, Q, arm=arm, degree=degree, seed=seed, binary=binary)
    return int(rec["recovered_scalar"])


def _ec_add_harness_only(p: int, a: int, P, Q):
    """Outer-harness-only Weierstrass point addition to synthesize coordinate challenges."""
    if P is None:
        return Q
    if Q is None:
        return P
    x1, y1 = P
    x2, y2 = Q
    if x1 == x2 and (y1 + y2) % p == 0:
        return None
    if x1 == x2:
        lam = ((3 * x1 * x1 + a) * pow(2 * y1, p - 2, p)) % p
    else:
        lam = ((y2 - y1) * pow((x2 - x1) % p, p - 2, p)) % p
    x3 = (lam * lam - x1 - x2) % p
    y3 = (lam * (x1 - x3) - y1) % p
    return (x3, y3)


def _ec_mul_harness_only(p: int, a: int, P, k: int):
    out = None
    cur = P
    while k > 0:
        if k & 1:
            out = _ec_add_harness_only(p, a, out, cur)
        k >>= 1
        if k:
            cur = _ec_add_harness_only(p, a, cur, cur)
    return out


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--binary", default=str(DEFAULT_BIN))
    ap.add_argument("--arm", default="qq-horner-pseudogcd")
    ap.add_argument("--self-test", action="store_true", help="Verify sample scalars on fresh-p131-d3")
    ap.add_argument("--exhaust", action="store_true", help="Verify all r-1 nonzero scalars on fresh-p131-d3")
    args = ap.parse_args()

    # Deterministic `fresh-p131-d3` public control curve (seed 0x627d95d5a3245177):
    # Check parameters from `results-summary.json` if present, otherwise locate generator via Rust output.
    summary_path = Path(__file__).resolve().parents[1] / "results-summary.json"
    if not summary_path.is_file():
        print(f"missing {summary_path}; run `ca-icx qq-prym-relations suite` first", file=sys.stderr)
        return 2
    summary = json.loads(summary_path.read_text())
    ctrl = summary["track_c_coordinate_only_dlp"]["exhaustive_control_fresh_p131_d3"]["curve"]
    E = {"p": ctrl["p"], "a": ctrl["a"], "b": ctrl["b"], "order": ctrl["group_order"]}
    G = tuple(ctrl["generator"])
    order = int(E["order"])

    scalars = list(range(1, order)) if args.exhaust else [1, 2, 7, 19, 64, order - 2, order - 1]
    for d in scalars:
        Q = _ec_mul_harness_only(E["p"], E["a"], G, d)
        assert Q is not None
        got = eval_point(E, G, Q, arm=args.arm, degree=3, binary=args.binary)
        if got != d:
            print(f"FAIL: scalar={d} Q={Q} recovered={got}", file=sys.stderr)
            return 1
    print(json.dumps({"status": "ok", "arm": args.arm, "checked_scalars": len(scalars), "order": order}))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
