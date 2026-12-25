#!/usr/bin/env python3
"""Coordinate-input evaluator for the `lift-bounded` phase-1 measurement claim.

AGENTS.md section 2 binds every PCC claim to an executable
``eval_point(E, G, Q)`` that takes the target by its coordinates alone and is
exercised across every nonzero scalar of a finite control curve.  This file
is that evaluator for the lift-bounded oracle (research/lift_bounded_oracle_20261212,
PR #2723): it runs the lab's Rust pipeline (``ca-ic bench --prime-curve ...
--target-point QX,QY``) with one of three arms on a prime-order curve given as
``E = (p, a, b, n)``, reads the recovered logarithm ``k`` back when there is
one, and checks ``[k]G = Q`` with its own arithmetic.  Nothing here knows the
scalar: the Rust side plants nothing when ``--target-point`` is given.

Arms (the same plug-ins and parameters as the phase-1 lead specs, m = 2):

- ``baseline``  prime-abscissa factor base + generic ``mitm``;
- ``modp``      ``lift-bounded:mode=modp`` (the bounded finite-field relations
                without lifting, the ceiling of any lifting oracle);
- ``lift``      ``lift-bounded:mode=lift,sieve=p,shift=0`` (relations certified
                exactly over Q on the lift curve through the lifted points).

``eval_point`` returns ``k`` when the arm recovers a logarithm that passes
``[k]G = Q`` here; when the arm exhausts its trial budget without one (the
lift arm's measured behaviour) it returns ``k = None`` with the oracle's own
counters (bounded mod-p relations seen, exact lifts certified), so a negative
is a recorded outcome, not an exception.  It raises when the point is not in
the prime-order group, the tool fails, or a recovered ``k`` has ``[k]G ≠ Q``.

    python3 eval_point.py --self-test
    python3 eval_point.py --point QX,QY [--arm baseline|modp|lift]
    python3 eval_point.py --exhaust --out eval_point_exhaustive.json

``--exhaust`` evaluates the three arms on every ``d`` in ``1..n-1`` of the
control curve (the 10-bit P-256-shaped toy, ``n = 977``, the same control the
isogeny-pullback claim used), with 16 same-target rho runs per query for the
arms that solve, and writes per-arm counts, S statistics, every failure, the
binary's SHA-256 and the command template.  Python 3 standard library only;
it shares no code with the Rust pipeline it drives.
"""
from __future__ import annotations

import argparse
import datetime as dt
import hashlib
import json
import math
import os
import platform
import subprocess
import sys
import time
from pathlib import Path

# The control curve: the P-256-shaped toy at 10 bits (largest p ≡ 3 mod 4
# below 2^10, a = −3, smallest b with prime order).
CONTROL = {"p": 1019, "a": 1016, "b": 15, "n": 977, "gx": 2, "gy": 400}
CONTROL_SIZE = 24
HERE = Path(__file__).resolve().parent
DEFAULT_BINARY = HERE.parents[2] / "suite" / "target" / "release" / "ca-ic"
ORACLES = {
    "baseline": "mitm:m={m}",
    "modp": "lift-bounded:mode=modp,m={m}",
    "lift": "lift-bounded:mode=lift,sieve=p,shift=0,m={m}",
}

Point = tuple[int, int] | None  # None is the point at infinity


# ── independent arithmetic (used only to check the tool's answer) ──────

def _is_prime(n: int) -> bool:
    if n < 2:
        return False
    for q in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % q == 0:
            return n == q
    d, s = n - 1, 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):  # exact below 3.3e24
        x = pow(a, d, n)
        if x in (1, n - 1):
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def on_curve(E: dict, P: Point) -> bool:
    if P is None:
        return True
    x, y = P
    p = E["p"]
    return 0 <= x < p and 0 <= y < p and (y * y - (x * x * x + E["a"] * x + E["b"])) % p == 0


def add(E: dict, P: Point, Q: Point) -> Point:
    if P is None:
        return Q
    if Q is None:
        return P
    p = E["p"]
    (x1, y1), (x2, y2) = P, Q
    if x1 == x2:
        if (y1 + y2) % p == 0:
            return None
        lam = (3 * x1 * x1 + E["a"]) * pow(2 * y1, -1, p) % p
    else:
        lam = (y2 - y1) * pow(x2 - x1, -1, p) % p
    x3 = (lam * lam - x1 - x2) % p
    return (x3, (lam * (x1 - x3) - y1) % p)


def mul(E: dict, k: int, P: Point) -> Point:
    R: Point = None
    while k > 0:
        if k & 1:
            R = add(E, R, P)
        P = add(E, P, P)
        k >>= 1
    return R


def curve_of(E) -> dict:
    """``E`` as a dict ``{p, a, b, n}`` from a dict, a tuple or ``P,A,B,N``."""
    if isinstance(E, str):
        E = [int(t) for t in E.split(",")]
    if isinstance(E, (list, tuple)):
        E = dict(zip(("p", "a", "b", "n"), E))
    E = {k: int(E[k]) for k in ("p", "a", "b", "n")}
    if not _is_prime(E["p"]) or not _is_prime(E["n"]):
        raise ValueError("eval_point: p and n must be prime (cofactor 1)")
    return E


def point_of(P) -> tuple[int, int]:
    if isinstance(P, str):
        P = [int(t) for t in P.split(",")]
    return (int(P[0]), int(P[1]))


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


# ── the evaluator ──────────────────────────────────────────────────────

def eval_point(E, G, Q, *, arm: str = "lift", size: int = CONTROL_SIZE, m: int = 2,
               rho_runs: int = 16, max_trials: int = 20000, seed: int = 20261213,
               binary: Path | str | None = None, timeout: float = 600.0) -> dict:
    """The logarithm of ``Q`` to base ``G`` on ``E``, from coordinates alone.

    Runs the lab's pipeline with the arm's oracle, reads ``k`` back and checks
    ``[k]G = Q`` here.  Returns ``{"k", "solved", "exhausted", "s", "rho_s",
    "s_over_rho", "hit_rate", "relations_found", "lift_modp_relations",
    "lift_exact_certified", "tool_verified", "command"}``; ``k`` is ``None``
    when the arm exhausted its trial budget without a logarithm.  Raises when
    the point is not in the prime-order group, the tool fails, or a recovered
    ``k`` has ``[k]G ≠ Q``.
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
            raise ValueError(f"eval_point: [n]{name} ≠ O")
    binary = Path(binary or DEFAULT_BINARY)
    cmd = [
        str(binary), "bench",
        "--prime-curve", f"{E['p']},{E['a']},{E['b']},{E['n']},{G[0]},{G[1]}",
        "--target-point", f"{Q[0]},{Q[1]}",
        "--factor-base", f"prime-abscissa:size={size}",
        "--oracle", ORACLES[arm].format(m=m),
        "--rho-runs", str(rho_runs),
        "--repeats", "1",
        "--seed", str(seed),
        "--max-trials", str(max_trials),
        "--json",
    ]
    proc = subprocess.run(cmd, capture_output=True, text=True, timeout=timeout)
    # ca-ic exits 1 when its row did not verify (an exhausted budget); the
    # report on stdout still says what happened and is read either way.
    if proc.returncode not in (0, 1) or not proc.stdout.strip():
        raise RuntimeError(f"eval_point: ca-ic exited {proc.returncode}: {proc.stderr.strip()[-400:]}")
    report = json.loads(proc.stdout)
    rows = report["rows"]
    if len(rows) != 1:
        raise RuntimeError(f"eval_point: expected one row, got {len(rows)}: {report.get('configurations_skipped')}")
    row = rows[0]
    dec = row.get("decomposition") or {}
    native = (dec.get("cost") or {}).get("native") or {}
    k = row.get("recovered")
    out = {
        "k": None,
        "solved": False,
        "exhausted": bool(row.get("exhausted")),
        "s": row.get("s"),
        "rho_s": row.get("rho_s"),
        "s_over_rho": row.get("s_over_rho"),
        "hit_rate": dec.get("hit_rate"),
        "relations_found": dec.get("relations_found"),
        "lift_modp_relations": native.get("lift_modp_relations"),
        "lift_exact_certified": native.get("lift_exact_certified"),
        "tool_verified": bool(row.get("verified")),
        "command": " ".join(cmd),
    }
    if k is None:
        if not out["exhausted"]:
            raise RuntimeError("eval_point: the pipeline recovered no logarithm and did not report an exhausted budget")
        return out
    k = int(k)
    if not (1 <= k < E["n"]) or mul(E, k, G) != Q:
        raise RuntimeError(f"eval_point: [k]G ≠ Q for the recovered k = {k}")
    out.update(k=k, solved=True)
    return out


# ── exhaustive control run ─────────────────────────────────────────────

def geomean(xs: list) -> float | None:
    xs = [x for x in xs if x is not None and x > 0]
    return math.exp(sum(math.log(x) for x in xs) / len(xs)) if xs else None


def exhaust(E: dict, G: tuple[int, int], *, size: int, binary: Path, rho_runs: int, max_trials: int,
            arms=("baseline", "modp", "lift"), progress=None) -> dict:
    """Every ``d`` in ``1..n-1``: ``Q = [d]G`` is formed here, the evaluator
    sees only its coordinates, and a recovered answer must equal ``d``."""
    started = dt.datetime.now(dt.timezone.utc)
    t0 = time.monotonic()
    out = {
        "schema": "eval-point.exhaustive/v1",
        "lead_id": "LIFT-01-bounded-point-lifting",
        "control_curve": {**E, "gx": G[0], "gy": G[1]},
        "size": size, "m": 2, "rho_runs_per_query": rho_runs, "max_trials_per_query": max_trials,
        "binary": {"path": str(binary), "sha256": sha256_file(binary)},
        "evaluator": {"path": str(Path(__file__).resolve()), "sha256": sha256_file(Path(__file__))},
        "host": {"platform": platform.platform(), "cpus": os.cpu_count()},
        "started_at": started.isoformat(timespec="seconds"),
        "arms": {},
    }
    for arm in arms:
        s_vals, rho_vals, ratio_vals, hit_vals, failures, unsolved = [], [], [], [], [], []
        solved = modp_total = certified_total = 0
        template = None
        Q: Point = None
        for d in range(1, E["n"]):
            Q = add(E, Q, G)  # [d]G by repeated addition, independent of the tool
            assert Q is not None
            try:
                r = eval_point(E, G, Q, arm=arm, size=size, rho_runs=rho_runs, max_trials=max_trials, binary=binary)
            except Exception as exc:  # noqa: BLE001 - every outcome is recorded
                failures.append({"d": d, "error": str(exc)[:300]})
                continue
            template = template or r["command"].replace(f"--target-point {Q[0]},{Q[1]}", "--target-point QX,QY")
            modp_total += r["lift_modp_relations"] or 0
            certified_total += r["lift_exact_certified"] or 0
            if r["k"] is None:
                unsolved.append(d)
                continue
            if r["k"] != d:
                failures.append({"d": d, "error": f"recovered {r['k']}"})
                continue
            solved += 1
            s_vals.append(r["s"])
            rho_vals.append(r["rho_s"])
            ratio_vals.append(r["s_over_rho"])
            hit_vals.append(r["hit_rate"])
            if progress and d % 100 == 0:
                progress(f"{arm}: {d}/{E['n'] - 1} solved={solved} unsolved={len(unsolved)} failures={len(failures)}")
        out["arms"][arm] = {
            "scalars": E["n"] - 1,
            "solved": solved,
            "unsolved_exhausted": len(unsolved),
            "unsolved_scalars": unsolved if len(unsolved) <= 50 else unsolved[:50] + ["..."],
            "failures": failures,
            "all_solved": solved == E["n"] - 1,
            "s_geomean": geomean(s_vals),
            "s_min": min(s_vals) if s_vals else None,
            "s_max": max(s_vals) if s_vals else None,
            "rho_s_geomean": geomean(rho_vals),
            "s_over_rho_geomean": geomean(ratio_vals),
            "hit_rate_mean": sum(hit_vals) / len(hit_vals) if hit_vals else None,
            "lift_modp_relations_total": modp_total if arm != "baseline" else None,
            "lift_exact_certified_total": certified_total if arm != "baseline" else None,
            "command_template": template,
        }
    out["wall_seconds"] = round(time.monotonic() - t0, 1)
    out["finished_at"] = dt.datetime.now(dt.timezone.utc).isoformat(timespec="seconds")
    out["note"] = ("Every number is [pcc:unverified] until a claim cites this file. The control curve is "
                   "toy-sized; S and S/rho here are the evaluator's cost on it, not the phase-1 measurement. "
                   "An unsolved scalar is an arm that exhausted max_trials without a logarithm (the lift arm's "
                   "measured behaviour), recorded, not a tool failure.")
    return out


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--curve", default=None, help="P,A,B,N,GX,GY (default: the 10-bit control curve)")
    ap.add_argument("--point", default=None, help="QX,QY to evaluate once")
    ap.add_argument("--arm", default="lift", choices=tuple(ORACLES))
    ap.add_argument("--size", type=int, default=CONTROL_SIZE)
    ap.add_argument("--rho-runs", type=int, default=16)
    ap.add_argument("--max-trials", type=int, default=20000)
    ap.add_argument("--binary", default=None)
    ap.add_argument("--exhaust", action="store_true", help="every d in 1..n-1, all three arms")
    ap.add_argument("--self-test", action="store_true", help="one known scalar per arm")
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
        rc = 0
        for arm in ORACLES:
            r = eval_point(E, G, Q, arm=arm, **kw)
            print(f"{arm}: k={r['k']} (expected {d}) solved={r['solved']} exhausted={r['exhausted']} "
                  f"S={r['s']} modp_relations={r['lift_modp_relations']} certified={r['lift_exact_certified']}")
            if arm != "lift" and r["k"] != d:
                rc = 1
            if arm == "lift" and r["k"] not in (None, d):
                rc = 1
        return rc
    if a.point:
        print(json.dumps(eval_point(E, G, point_of(a.point), arm=a.arm, **kw), indent=1))
        return 0
    if a.exhaust:
        out = exhaust(E, G, progress=lambda msg: print(msg, file=sys.stderr, flush=True), **kw)
        text = json.dumps(out, indent=1, sort_keys=True) + "\n"
        if a.out:
            Path(a.out).write_text(text)
        else:
            sys.stdout.write(text)
        print("; ".join(f"{k}: solved {v['solved']}/{v['scalars']}, unsolved {v['unsolved_exhausted']}, "
                        f"failures {len(v['failures'])}" for k, v in out["arms"].items()), file=sys.stderr)
        return 0 if not any(v["failures"] for v in out["arms"].values()) else 1
    ap.print_help()
    return 2


if __name__ == "__main__":
    sys.exit(main())
