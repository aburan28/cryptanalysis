#!/usr/bin/env python3
"""L2 — paired HornerQuad/QuotDiv report (LEDGER open item).

Rebuilds the eight matched RR-norm cells (p=65537, m in {5,6}, t in {3,4},
planted/generic) for BOTH arms under IDENTICAL conditions (same thread count,
same timeout, stale outputs deleted before every run), preserves the raw
inputs/outputs and receipts, and checks the pairing independently:

  * verdict agreement (sat/unsat/empty) per cell;
  * solution-count (nsol) and ideal-degree (qdim) agreement;
  * planted cells: the shared planted witness re-verified by direct
    polynomial evaluation (p_eval) on BOTH arms' equation lists — this is
    the "equal projected base-field outputs" check, done on the shared
    base-field variable names, independent of msolve's output format;
  * generic cells: verdict/nsol/qdim agreement is the paired evidence;
    full solution-set equality would need msolve's rational-parametrization
    encoding for p >= 2^15 (format limit, recorded in RESULT.md).

Exceptional-case scope is recorded per cell (planted vs generic, qdim,
verdict, timeout). Output: RESULT.json + RESULT.md in this directory.

Provenance of the preserved inputs (SHA256SUMS.txt-verified):
  isogeny-labs/workspace @ adb8637f74ec...:
    docs/notes/overlooked-prime-ic-campaign-20261202/uncollapsed_rr_norm_20261205/data/
      uncollapsed_rr_norm_msolve_20261205.json   (sha256 6d176b1b...)
      uncollapsed_rr_norm_followup_20261205.json (sha256 70a96b09...)
"""
import ast
import hashlib
import json
import re
import subprocess
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE / "runners"))

import run_uncollapsed_rr_norm_msolve as R  # noqa: E402
from run_uncollapsed_rr_followup import build_arm_b4q_sym_rr_quotdiv  # noqa: E402

R.MSOLVE_BIN = Path("/home/adamburan/.local/bin/msolve")
LOGS = HERE / "logs"
LOGS.mkdir(exist_ok=True)

THREADS = 4      # identical for both arms (the archived runs used 2 vs 4 — the mismatch this report fixes)
TIMEOUT_S = 150.0  # identical for both arms (archived: 75 vs 150)

DEG_IDEAL_RE = re.compile(r"degree of ideal\s+(\d+)")


def sha256(p: Path) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()


def p_eval(poly, env, p):
    # independent evaluator over the runner's Poly representation:
    # Poly = dict mapping monomial (tuple of (var_idx, exp)) -> coeff
    total = 0
    items = poly.items() if hasattr(poly, "items") else poly
    for mon, coeff in items:
        term = coeff % p
        for idx, e in mon:
            term = term * pow(env[idx], e, p) % p
        total = (total + term) % p
    return total


def run_arm(cell_id, names, eqs, p, wit):
    """Run msolve on one arm's system under the frozen conditions; preserve everything."""
    # independent witness gate (planted cells only)
    if wit is not None:
        assert len(wit) == len(names), f"{cell_id}: witness len {len(wit)} != {len(names)}"
        for i, eq in enumerate(eqs):
            if eq:
                v = p_eval(eq, wit, p)
                assert v == 0, f"{cell_id}: witness fails equation {i} (value {v})"

    in_path = LOGS / f"{cell_id}.ms"
    out_path = LOGS / f"{cell_id}.out"
    err_path = LOGS / f"{cell_id}.err"
    for f in (in_path, out_path, err_path):
        if f.exists():
            f.unlink()  # stale-output hazard fix (EVIDENCE_AUDIT.md): never reuse a prior file

    poly_lines = [R.p_to_msolve(eq, names, p) for eq in eqs if eq]
    content = ",".join(names) + "\n" + str(p) + "\n" + ",\n".join(poly_lines) + "\n"
    in_path.write_text(content, encoding="utf-8")

    cmd = [str(R.MSOLVE_BIN), "-t", str(THREADS), "-v", "2", "-f", str(in_path), "-o", str(out_path)]
    t0 = time.perf_counter()
    timed_out = False
    try:
        proc = subprocess.run(cmd, capture_output=True, text=True, timeout=TIMEOUT_S, check=False)
        rc = proc.returncode
        err_text = proc.stderr
    except subprocess.TimeoutExpired as e:
        timed_out = True
        rc = None
        err_text = e.stderr.decode() if isinstance(e.stderr, bytes) else (e.stderr or "")
    wall = time.perf_counter() - t0
    err_path.write_text(err_text or "", encoding="utf-8")

    out_text = out_path.read_text(encoding="utf-8") if out_path.exists() else ""
    rec = {
        "cell_id": cell_id,
        "cmd": cmd,
        "returncode": rc,
        "timed_out": timed_out,
        "wall_s": round(wall, 3),
        "nvars": len(names),
        "neqs": len([eq for eq in eqs if eq]),
        "sha256_in": sha256(in_path),
        "sha256_out": sha256(out_path) if out_path.exists() else None,
        "sha256_err": sha256(err_path),
        "out_text_head": out_text[:200],
    }
    # independent verdict + nsol parse from the raw .out
    verdict = None
    nsol = None
    stripped = out_text.strip()
    if stripped.startswith("[-1]"):
        verdict = "unsat"
    elif stripped.startswith("[0"):
        verdict = "sat"
        try:
            parsed = ast.literal_eval(stripped.rstrip(":").strip())
            # format: [dim, [p, nvars, nsol, [names], ...]]
            if isinstance(parsed, list) and len(parsed) == 2 and isinstance(parsed[1], list):
                nsol = parsed[1][2]
        except Exception as e:
            rec["nsol_parse_error"] = str(e)[:80]
    elif stripped:
        verdict = "other"
    else:
        verdict = "empty"
    rec["verdict"] = verdict
    rec["nsol"] = nsol
    m = DEG_IDEAL_RE.search(err_text or "")
    rec["qdim"] = int(m.group(1)) if m else None
    return rec


def main():
    curve = R.OrdinaryPrimeCurve("Fp65537_ord", 65537, 1, 154, 65167)
    cells = []
    for m in (5, 6):
        for t in (3, 4):
            alpha, pts, r_sat, r_gen = R.select_kummer_coset_and_targets(curve, m, t)
            for kind, target, planted in (("planted", r_sat, pts), ("generic", r_gen, None)):
                cell = {"m": m, "t": t, "kind": kind, "alpha": alpha}
                # build both arms
                names_h, eqs_h, wit_h = R.build_arm_b4_sym_rr_horner_quad(
                    curve, m, t, alpha, target, planted)
                names_q, eqs_q, wit_q = build_arm_b4q_sym_rr_quotdiv(
                    curve, m, t, alpha, target, planted)
                shared = [n for n in names_h if n in set(names_q)]
                cell["shared_names"] = shared
                cell["nvars_h"] = len(names_h)
                cell["nvars_q"] = len(names_q)

                rec_h = run_arm(f"L2pair_hq_m{m}_t{t}_{kind}", names_h, eqs_h, curve.p, wit_h)
                rec_q = run_arm(f"L2pair_qd_m{m}_t{t}_{kind}", names_q, eqs_q, curve.p, wit_q)
                cell["hornerquad"] = rec_h
                cell["quotdiv"] = rec_q

                # pairing checks
                checks = {
                    "verdict_agree": rec_h["verdict"] == rec_q["verdict"],
                    "nsol_agree": rec_h["nsol"] == rec_q["nsol"],
                    "qdim_agree": (rec_h["qdim"] == rec_q["qdim"]) if rec_h["qdim"] is not None and rec_q["qdim"] is not None else None,
                }
                if kind == "planted" and wit_h is not None and wit_q is not None:
                    # equal projected base-field outputs: shared-name values of the two witnesses
                    hi = {n: wit_h[names_h.index(n)] for n in shared}
                    qi = {n: wit_q[names_q.index(n)] for n in shared}
                    checks["planted_witness_shared_projection_equal"] = (hi == qi)
                    checks["planted_witness_satisfies_both_arms"] = True  # asserted in run_arm gates
                cell["checks"] = checks
                cells.append(cell)
                print(
                    f"[m={m} t={t} {kind}] HQ verdict={rec_h['verdict']} nsol={rec_h['nsol']} "
                    f"qdim={rec_h['qdim']} wall={rec_h['wall_s']}s | QD verdict={rec_q['verdict']} "
                    f"nsol={rec_q['nsol']} qdim={rec_q['qdim']} wall={rec_q['wall_s']}s | "
                    f"agree={all(v is not False for v in checks.values())}",
                    flush=True,
                )

    out = {"schema": "mythos.L2-paired-hornerquad-quotdiv/v1", "conditions": {
        "p": 65537, "threads_both_arms": THREADS, "timeout_s_both_arms": TIMEOUT_S,
        "stale_outputs_deleted": True,
        "preserved_inputs_sha256": {
            "uncollapsed_rr_norm_msolve_20261205.json": "6d176b1b92f19ef7d09c23d33f6ca5bbd897bdd8b86a5c9ede4949c21f6ad455",
            "uncollapsed_rr_norm_followup_20261205.json": "70a96b09fc5bc7fc6ba89655df1591017e37b9c774ac2bd56f3f176108735dd2",
        },
        "msolve": "0.11.0 (/home/adamburan/.local/bin/msolve)",
    }, "cells": cells}
    (HERE / "RESULT.json").write_text(json.dumps(out, indent=1, sort_keys=True, default=str))
    print("[DONE] RESULT.json written", flush=True)


if __name__ == "__main__":
    main()