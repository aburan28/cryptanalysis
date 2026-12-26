#!/usr/bin/env python3
"""Coordinate-input evaluator for the lift-window measurement (LIFT-02).

The same contract as the evaluator of the shift = 0 study
(`research/lift_bounded_oracle_20261212/validation/eval_point.py`, pinned by
claim PCC-20261213-c02207 and therefore not edited here): `eval_point(E, G, Q)`
takes the target by its coordinates alone, drives the lab's Rust pipeline
(`ca-ic bench --prime-curve ... --target-point QX,QY`) and checks `[k]G = Q`
with its own arithmetic.  The arithmetic, the control curve and the argument
handling are imported from that file, so there is one implementation of each;
what this file adds is the **window**: a `shift` parameter, so the realization
rate of the lift arm can be measured at `shift = 0` and `shift = 1` on the same
curve, the same targets and the same budget.

    python3 eval_point.py --self-test
    python3 eval_point.py --point QX,QY [--arm baseline|modp|lift] [--shift J]
    python3 eval_point.py --exhaust --out eval_point_window.json

`--exhaust` evaluates every nonzero scalar of the 10-bit control curve for the
lift arm at `shift = 0` and `shift = 1` and writes, per window, the solved and
exhausted counts, the bounded mod-p relations seen, the exact lifts certified,
how many of those the naive lift already had (`lift_exact_certified_naive`,
cryptanalysis #2735) and the resulting realization rate.  Python 3 standard
library only.
"""
from __future__ import annotations

import argparse
import datetime as dt
import importlib.util
import json
import math
import os
import platform
import subprocess
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
BASE = HERE.parents[1] / "lift_bounded_oracle_20261212" / "validation" / "eval_point.py"
_spec = importlib.util.spec_from_file_location("eval_point_shift0", BASE)
_m = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(_m)
# one implementation of the arithmetic, the control curve and the parsing
CONTROL, CONTROL_SIZE = _m.CONTROL, _m.CONTROL_SIZE
DEFAULT_BINARY = _m.DEFAULT_BINARY
add, mul, on_curve, curve_of, point_of, sha256_file, geomean = (
    _m.add, _m.mul, _m.on_curve, _m.curve_of, _m.point_of, _m.sha256_file, _m.geomean)

ORACLES = {
    "baseline": "mitm:m={m}",
    "modp": "lift-bounded:mode=modp,m={m}",
    "lift": "lift-bounded:mode=lift,sieve=p,shift={shift},m={m}",
}


def eval_point(E, G, Q, *, arm: str = "lift", shift: int = 1, size: int = CONTROL_SIZE, m: int = 2,
               rho_runs: int = 16, max_trials: int = 20000, seed: int = 20261213,
               binary: Path | str | None = None, timeout: float = 1800.0) -> dict:
    """The logarithm of ``Q`` to base ``G`` on ``E``, from coordinates alone,
    with the lift arm's window set by ``shift``.

    Returns the same record as the shift = 0 evaluator plus ``shift`` and
    ``lift_exact_certified_naive``; ``k`` is ``None`` when the arm exhausted
    its trial budget without a logarithm.  Raises when the point is not in the
    prime-order group, the tool fails, or a recovered ``k`` has ``[k]G != Q``.
    """
    if arm not in ORACLES:
        raise ValueError(f"eval_point: unknown arm {arm!r}; one of {sorted(ORACLES)}")
    E = curve_of(E)
    G = point_of(G)
    Q = point_of(Q)
    for name, P in (("G", G), ("Q", Q)):
        if not on_curve(E, P):
            raise ValueError(f"eval_point: {name} is not on E")
        if mul(E, E["n"], P) is not None:
            raise ValueError(f"eval_point: [n]{name} != O")
    binary = Path(binary or DEFAULT_BINARY)
    cmd = [
        str(binary), "bench",
        "--prime-curve", f"{E['p']},{E['a']},{E['b']},{E['n']},{G[0]},{G[1]}",
        "--target-point", f"{Q[0]},{Q[1]}",
        "--factor-base", f"prime-abscissa:size={size}",
        "--oracle", ORACLES[arm].format(m=m, shift=shift),
        "--rho-runs", str(rho_runs),
        "--repeats", "1",
        "--seed", str(seed),
        "--max-trials", str(max_trials),
        "--json",
    ]
    proc = subprocess.run(cmd, capture_output=True, text=True, timeout=timeout)
    # ca-ic exits 1 when its row did not verify (an exhausted budget)
    if proc.returncode not in (0, 1) or not proc.stdout.strip():
        raise RuntimeError(f"eval_point: ca-ic exited {proc.returncode}: {proc.stderr.strip()[-400:]}")
    report = json.loads(proc.stdout)
    rows = report["rows"]
    if len(rows) != 1:
        raise RuntimeError(f"eval_point: expected one row, got {len(rows)}")
    row = rows[0]
    dec = row.get("decomposition") or {}
    native = (dec.get("cost") or {}).get("native") or {}
    out = {
        "k": None, "solved": False, "shift": shift,
        "exhausted": bool(row.get("exhausted")),
        "s": row.get("s"), "rho_s": row.get("rho_s"), "s_over_rho": row.get("s_over_rho"),
        "hit_rate": dec.get("hit_rate"), "relations_found": dec.get("relations_found"),
        "lift_modp_relations": native.get("lift_modp_relations"),
        "lift_exact_certified": native.get("lift_exact_certified"),
        "lift_exact_certified_naive": native.get("lift_exact_certified_naive"),
        "lift_cells": native.get("lift_cells"), "lift_candidates": native.get("lift_candidates"),
        "tool_verified": bool(row.get("verified")), "command": " ".join(cmd),
    }
    k = row.get("recovered")
    if k is None:
        if not out["exhausted"]:
            raise RuntimeError("eval_point: no logarithm and no exhausted budget")
        return out
    k = int(k)
    if not (1 <= k < E["n"]) or mul(E, k, G) != Q:
        raise RuntimeError(f"eval_point: [k]G != Q for the recovered k = {k}")
    out.update(k=k, solved=True)
    return out


def exhaust(E: dict, G, *, size: int, binary: Path, rho_runs: int, max_trials: int,
            shifts=(0, 1), progress=None) -> dict:
    """Every ``d`` in ``1..n-1``: ``Q = [d]G`` is formed here, the evaluator
    sees only its coordinates, and a recovered answer must equal ``d``.  One
    pass per window, on the same targets."""
    t0 = time.monotonic()
    out = {
        "schema": "eval-point.window/v1", "lead_id": "LIFT-02-lift-window",
        "control_curve": {**E, "gx": G[0], "gy": G[1]},
        "size": size, "m": 2, "rho_runs_per_query": rho_runs, "max_trials_per_query": max_trials,
        "binary": {"path": str(binary), "sha256": sha256_file(binary)},
        "evaluator": {"path": str(Path(__file__).resolve()), "sha256": sha256_file(Path(__file__)),
                      "imports": {"path": str(BASE), "sha256": sha256_file(BASE)}},
        "host": {"platform": platform.platform(), "cpus": os.cpu_count()},
        "started_at": dt.datetime.now(dt.timezone.utc).isoformat(timespec="seconds"),
        "windows": {},
    }
    for shift in shifts:
        s_vals, ratio_vals, failures, unsolved = [], [], [], []
        solved = modp = certified = naive = cells = candidates = 0
        template = None
        Q = None
        for d in range(1, E["n"]):
            Q = add(E, Q, G)
            try:
                r = eval_point(E, G, Q, arm="lift", shift=shift, size=size,
                               rho_runs=rho_runs, max_trials=max_trials, binary=binary)
            except Exception as exc:  # noqa: BLE001 - every outcome is recorded
                failures.append({"d": d, "error": str(exc)[:300]})
                continue
            template = template or r["command"].replace(f"--target-point {Q[0]},{Q[1]}", "--target-point QX,QY")
            modp += r["lift_modp_relations"] or 0
            certified += r["lift_exact_certified"] or 0
            naive += r["lift_exact_certified_naive"] or 0
            cells += r["lift_cells"] or 0
            candidates += r["lift_candidates"] or 0
            if r["k"] is None:
                unsolved.append(d)
                continue
            if r["k"] != d:
                failures.append({"d": d, "error": f"recovered {r['k']}"})
                continue
            solved += 1
            s_vals.append(r["s"])
            ratio_vals.append(r["s_over_rho"])
            if progress and d % 100 == 0:
                progress(f"shift={shift}: {d}/{E['n'] - 1} solved={solved} unsolved={len(unsolved)}")
        out["windows"][str(shift)] = {
            "window_cells_per_candidate": (2 * shift + 1) ** 6,
            "scalars": E["n"] - 1, "solved": solved, "unsolved_exhausted": len(unsolved),
            "failures": failures,
            "bounded_modp_relations": modp, "exact_certified": certified,
            "exact_certified_naive": naive, "window_only_certified": certified - naive,
            "lift_cells": cells, "lift_candidates": candidates,
            "cells_per_candidate": (cells / candidates) if candidates else None,
            "realization_rate": (certified / modp) if modp else None,
            "s_geomean": geomean(s_vals), "s_over_rho_geomean": geomean(ratio_vals),
            "command_template": template,
        }
    a, b = (out["windows"].get(str(s)) for s in (0, 1))
    if a and b and a["realization_rate"]:
        out["rate_ratio_shift1_over_shift0"] = b["realization_rate"] / a["realization_rate"]
        out["work_ratio_cells_per_candidate"] = (b["cells_per_candidate"] / a["cells_per_candidate"]
                                                 if a["cells_per_candidate"] else None)
    out["wall_seconds"] = round(time.monotonic() - t0, 1)
    out["finished_at"] = dt.datetime.now(dt.timezone.utc).isoformat(timespec="seconds")
    out["note"] = ("Every number is [pcc:unverified] until a claim cites this file. The control curve is "
                   "toy-sized: these rates are the p = 1019 point of the window law, not the phase-1 "
                   "measurement. An unsolved scalar is an arm that used max_trials without a logarithm.")
    return out


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--curve", default=None, help="P,A,B,N,GX,GY (default: the 10-bit control curve)")
    ap.add_argument("--point", default=None, help="QX,QY to evaluate once")
    ap.add_argument("--arm", default="lift", choices=tuple(ORACLES))
    ap.add_argument("--shift", type=int, default=1)
    ap.add_argument("--size", type=int, default=CONTROL_SIZE)
    ap.add_argument("--rho-runs", type=int, default=16)
    ap.add_argument("--max-trials", type=int, default=20000)
    ap.add_argument("--binary", default=None)
    ap.add_argument("--exhaust", action="store_true", help="every d in 1..n-1, shift = 0 and 1")
    ap.add_argument("--self-test", action="store_true", help="one known scalar per window")
    ap.add_argument("--out", default=None)
    a = ap.parse_args(argv)
    if a.curve:
        parts = [int(t) for t in a.curve.split(",")]
        E, G = curve_of(parts[:4]), (parts[4], parts[5])
    else:
        E, G = curve_of(CONTROL), (CONTROL["gx"], CONTROL["gy"])
    binary = Path(a.binary or DEFAULT_BINARY)
    kw = dict(size=a.size, rho_runs=a.rho_runs, max_trials=a.max_trials, binary=binary)
    if a.self_test:
        d = 613
        Q = mul(E, d, G)
        for shift in (0, 1):
            r = eval_point(E, G, Q, arm="lift", shift=shift, **kw)
            print(f"shift={shift}: k={r['k']} (expected {d}) certified={r['lift_exact_certified']} "
                  f"naive={r['lift_exact_certified_naive']} cells={r['lift_cells']} S={r['s']}")
            if r["k"] not in (None, d):
                return 1
        return 0
    if a.point:
        print(json.dumps(eval_point(E, G, point_of(a.point), arm=a.arm, shift=a.shift, **kw), indent=1))
        return 0
    if a.exhaust:
        out = exhaust(E, G, progress=lambda m: print(m, file=sys.stderr, flush=True), **kw)
        text = json.dumps(out, indent=1, sort_keys=True) + "\n"
        Path(a.out).write_text(text) if a.out else sys.stdout.write(text)
        print("; ".join(f"shift {k}: solved {v['solved']}/{v['scalars']}, rate {v['realization_rate']}"
                        for k, v in out["windows"].items()), file=sys.stderr)
        return 0 if not any(v["failures"] for v in out["windows"].values()) else 1
    ap.print_help()
    return 2


if __name__ == "__main__":
    sys.exit(main())
