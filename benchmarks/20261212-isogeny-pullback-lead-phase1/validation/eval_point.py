#!/usr/bin/env python3
"""Coordinate-input evaluator for LEAD-isogeny-pullback-base-20261212.

AGENTS.md section 2 binds every PCC claim to an executable
``eval_point(E, G, Q)`` that takes the target by its coordinates alone, is
exercised across every nonzero scalar of a finite control curve, and charges
its cost against matched same-target Pollard rho.  This file is that
evaluator for the phase-1 measurement claim: it runs the lab's Rust
pipeline (``ca-ic bench --prime-curve ... --target-point QX,QY``) with the
lead's factor base (``isogeny-pullback``) or the baseline's
(``prime-abscissa``) on a prime-order curve given as ``E = (p, a, b, n)``,
reads the recovered logarithm ``k`` back, and checks ``[k]G = Q`` with
its own arithmetic.  Nothing here knows the scalar: the Rust side plants
nothing when ``--target-point`` is given, and the only check it can make is
the same ``[k]G = Q``.

    python3 eval_point.py --self-test
    python3 eval_point.py --point QX,QY [--arm lead|baseline]
    python3 eval_point.py --exhaust --out eval_point_exhaustive.json

``--exhaust`` evaluates both arms on every ``d`` in ``1..n-1`` of the
control curve (the 10-bit P-256-shaped toy, ``n = 977``, ``ell = 13`` its
smallest split prime), with 16 same-target rho runs per query, and writes
the per-arm counts, the geometric-mean S and S over matched rho, every
failure, the binary's SHA-256 and the command template.  Python 3 standard
library only; it shares no code with the producer's analysis or the Rust
pipeline it drives.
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
# below 2^10, a = −3, smallest b with prime order), as `ca-icx isogeny-class
# --p256-toy 10` prints it; ell = 13 is its smallest split prime.
CONTROL = {"p": 1019, "a": 1016, "b": 15, "n": 977, "gx": 2, "gy": 400}
CONTROL_ELL = 13
CONTROL_SIZE = 24
HERE = Path(__file__).resolve().parent
DEFAULT_BINARY = HERE.parents[2] / "suite" / "target" / "release" / "ca-ic"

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
    x, y = (int(P[0]), int(P[1]))
    return (x, y)


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


# ── the evaluator ──────────────────────────────────────────────────────

def factor_base(arm: str, size: int, ell: int | None, eigen: int, steps: int) -> str:
    if arm == "baseline":
        return f"prime-abscissa:size={size}"
    if arm == "lead":
        if ell is None:
            raise ValueError("eval_point: the lead arm needs ell (a split prime of E)")
        return f"isogeny-pullback:size={size},ell={ell},eigen={eigen},steps={steps}"
    raise ValueError(f"eval_point: unknown arm {arm!r}")


def eval_point(E, G, Q, *, arm: str = "lead", size: int = CONTROL_SIZE, ell: int | None = None,
               eigen: int = 0, steps: int = 1, m: int = 2, rho_runs: int = 16,
               seed: int = 20261212, binary: Path | str | None = None,
               timeout: float = 600.0) -> dict:
    """The logarithm of ``Q`` to base ``G`` on ``E``, from coordinates alone.

    Runs the lab's pipeline with the arm's factor base, reads ``k`` back and
    checks ``[k]G = Q`` here.  Returns ``{"k", "s", "rho_s", "s_over_rho",
    "hit_rate", "tool_verified", "command"}``; raises when the point is not
    in the prime-order group, the tool recovers nothing, or ``[k]G ≠ Q``.
    """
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
        "--factor-base", factor_base(arm, size, ell, eigen, steps),
        "--oracle", f"mitm:m={m}",
        "--rho-runs", str(rho_runs),
        "--repeats", "1",
        "--seed", str(seed),
        "--json",
    ]
    proc = subprocess.run(cmd, capture_output=True, text=True, timeout=timeout)
    if proc.returncode != 0:
        raise RuntimeError(f"eval_point: ca-ic exited {proc.returncode}: {proc.stderr.strip()[-400:]}")
    report = json.loads(proc.stdout)
    rows = report["rows"]
    if len(rows) != 1:
        raise RuntimeError(f"eval_point: expected one row, got {len(rows)}: {report.get('skipped')}")
    row = rows[0]
    k = row["recovered"]
    if k is None:
        raise RuntimeError("eval_point: the pipeline recovered no logarithm")
    k = int(k)
    if not (1 <= k < E["n"]) or mul(E, k, G) != Q:
        raise RuntimeError(f"eval_point: [k]G ≠ Q for the recovered k = {k}")
    return {
        "k": k,
        "s": row["s"],
        "rho_s": row.get("rho_s"),
        "s_over_rho": row.get("s_over_rho"),
        "hit_rate": row["decomposition"]["hit_rate"],
        "tool_verified": bool(row["verified"]),
        "command": " ".join(cmd),
    }


# ── exhaustive control run ─────────────────────────────────────────────

def geomean(xs: list[float]) -> float | None:
    xs = [x for x in xs if x is not None and x > 0]
    return math.exp(sum(math.log(x) for x in xs) / len(xs)) if xs else None


def exhaust(E: dict, G: tuple[int, int], *, ell: int, size: int, binary: Path, rho_runs: int,
            arms=("baseline", "lead"), progress=None) -> dict:
    """Every ``d`` in ``1..n-1``: ``Q = [d]G`` is formed here, the evaluator
    sees only its coordinates, and its answer must equal ``d``."""
    started = dt.datetime.now(dt.timezone.utc)
    t0 = time.monotonic()
    out = {
        "schema": "eval-point.exhaustive/v1",
        "lead_id": "LEAD-isogeny-pullback-base-20261212",
        "control_curve": {**E, "gx": G[0], "gy": G[1]},
        "ell": ell, "size": size, "m": 2, "rho_runs_per_query": rho_runs,
        "binary": {"path": str(binary), "sha256": sha256_file(binary)},
        "evaluator": {"path": str(Path(__file__).resolve()), "sha256": sha256_file(Path(__file__))},
        "host": {"platform": platform.platform(), "cpus": os.cpu_count()},
        "started_at": started.isoformat(timespec="seconds"),
        "arms": {},
    }
    for arm in arms:
        s_vals, rho_vals, ratio_vals, hit_vals, failures = [], [], [], [], []
        solved = 0
        template = None
        Q: Point = None
        for d in range(1, E["n"]):
            Q = add(E, Q, G)  # [d]G by repeated addition, independent of the tool
            assert Q is not None
            try:
                r = eval_point(E, G, Q, arm=arm, size=size, ell=ell, rho_runs=rho_runs, binary=binary)
            except Exception as exc:  # noqa: BLE001 - every outcome is recorded
                failures.append({"d": d, "error": str(exc)[:300]})
                continue
            if r["k"] != d:
                failures.append({"d": d, "error": f"recovered {r['k']}"})
                continue
            solved += 1
            s_vals.append(r["s"])
            rho_vals.append(r["rho_s"])
            ratio_vals.append(r["s_over_rho"])
            hit_vals.append(r["hit_rate"])
            template = template or r["command"].replace(f"--target-point {Q[0]},{Q[1]}", "--target-point QX,QY")
            if progress and d % 100 == 0:
                progress(f"{arm}: {d}/{E['n'] - 1} solved={solved} failures={len(failures)}")
        out["arms"][arm] = {
            "scalars": E["n"] - 1,
            "solved": solved,
            "failures": failures,
            "all_solved": solved == E["n"] - 1,
            "s_geomean": geomean(s_vals),
            "s_min": min(s_vals) if s_vals else None,
            "s_max": max(s_vals) if s_vals else None,
            "rho_s_geomean": geomean(rho_vals),
            "s_over_rho_geomean": geomean(ratio_vals),
            "hit_rate_mean": sum(hit_vals) / len(hit_vals) if hit_vals else None,
            "command_template": template,
        }
    b, l = out["arms"].get("baseline"), out["arms"].get("lead")
    if b and l and b["s_geomean"] and l["s_geomean"]:
        out["s_ratio_baseline_over_lead_geomean"] = b["s_geomean"] / l["s_geomean"]
    out["wall_seconds"] = round(time.monotonic() - t0, 1)
    out["finished_at"] = dt.datetime.now(dt.timezone.utc).isoformat(timespec="seconds")
    out["note"] = ("Every number is [pcc:unverified] until a claim cites this file. The control curve is "
                   "toy-sized; S and S/rho here are the evaluator's cost on it, not the phase-1 measurement.")
    return out


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--curve", default=None, help="P,A,B,N,GX,GY (default: the 10-bit control curve)")
    ap.add_argument("--point", default=None, help="QX,QY to evaluate once")
    ap.add_argument("--arm", default="lead", choices=("lead", "baseline"))
    ap.add_argument("--ell", type=int, default=None, help="split prime for the lead arm (default: the control's 13)")
    ap.add_argument("--size", type=int, default=CONTROL_SIZE)
    ap.add_argument("--rho-runs", type=int, default=16)
    ap.add_argument("--binary", default=None)
    ap.add_argument("--exhaust", action="store_true", help="every d in 1..n-1, both arms")
    ap.add_argument("--self-test", action="store_true", help="one known scalar per arm")
    ap.add_argument("--out", default=None)
    a = ap.parse_args(argv)
    if a.curve:
        parts = [int(t) for t in a.curve.split(",")]
        E, G = curve_of(parts[:4]), (parts[4], parts[5])
        ell = a.ell
    else:
        E, G = curve_of(CONTROL), (CONTROL["gx"], CONTROL["gy"])
        ell = a.ell if a.ell is not None else CONTROL_ELL
    binary = Path(a.binary or DEFAULT_BINARY)
    if a.self_test:
        for arm in ("baseline", "lead"):
            d = 613
            Q = mul(E, d, G)
            r = eval_point(E, G, Q, arm=arm, size=a.size, ell=ell, rho_runs=a.rho_runs, binary=binary)
            print(f"{arm}: k={r['k']} (expected {d}) S={r['s']:.3f} S/rho={r['s_over_rho']}")
            if r["k"] != d:
                return 1
        return 0
    if a.point:
        r = eval_point(E, G, point_of(a.point), arm=a.arm, size=a.size, ell=ell, rho_runs=a.rho_runs, binary=binary)
        print(json.dumps(r, indent=1))
        return 0
    if a.exhaust:
        out = exhaust(E, G, ell=ell, size=a.size, binary=binary, rho_runs=a.rho_runs,
                      progress=lambda msg: print(msg, file=sys.stderr, flush=True))
        text = json.dumps(out, indent=1, sort_keys=True) + "\n"
        if a.out:
            Path(a.out).write_text(text)
        else:
            sys.stdout.write(text)
        ok = all(v["all_solved"] for v in out["arms"].values())
        print(f"all solved: {ok}; S ratio baseline/lead {out.get('s_ratio_baseline_over_lead_geomean')}", file=sys.stderr)
        return 0 if ok else 1
    ap.print_help()
    return 2


if __name__ == "__main__":
    sys.exit(main())
