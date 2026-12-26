#!/usr/bin/env python3
"""Otto pinned verifier for CHAR0-XEDNI-HEIGHT-20261222 results and Lean 4 invariants."""
import json
import sys
from pathlib import Path

def reject(msg: str) -> int:
    print(json.dumps({"status": "reject", "detail": msg}))
    return 0

def main() -> int:
    raw = sys.stdin.read().strip()
    env = json.loads(raw) if raw else json.loads(Path(sys.argv[1]).read_text(encoding="utf-8"))
    art = env.get("artifact", env)
    root = Path(__file__).resolve().parent.parent
    data = json.loads((root / "results-summary.json").read_text(encoding="utf-8"))

    if data.get("experiment_id") != "CHAR0-XEDNI-HEIGHT-20261222":
        return reject("wrong experiment_id")
    pc = data["planted_control"]
    if pc["passed"] != 4 or pc["total"] != 4:
        return reject(f"planted control failed: {pc}")
    if data["falsifier"]["lll_kappa_hits_ge_2"] != 0:
        return reject("unexpected lll kappa >= 2 hit")
    if not (0.55 <= data["slope_lll_coeff"] <= 0.78):
        return reject(f"slope_lll_coeff out of range: {data['slope_lll_coeff']}")
    if not (0.85 <= data["slope_2d_coeff"] <= 1.10):
        return reject(f"slope_2d_coeff out of range: {data['slope_2d_coeff']}")
    for pr in data["primes"]:
        if pr["small_coeff_q_lift"]["q_integral_frac"] != 1.0:
            return reject(f"non-Q-integral m=3 relation at p={pr['p']}")

    lean_src = (root / "lean" / "XedniHeight.lean").read_text(encoding="utf-8")
    if "sorry" in lean_src or "admit" in lean_src or "axiom " in lean_src:
        return reject("Lean source contains sorry/admit/axiom")
    for thm in ["lattice2_det", "lattice3_det", "collinear_preserved_mod_p", "planted_control_collinear_mod_p"]:
        if f"theorem {thm}" not in lean_src:
            return reject(f"missing theorem {thm}")
    if art.get("planted_control_passed") != 4 or art.get("lll_kappa_hits_ge_2") != 0:
        return reject("artifact mismatch")
    print(json.dumps({"status": "accept", "detail": "CHAR0-XEDNI-HEIGHT-20261222 results invariants and zero-sorry XedniHeight.lean verified"}))
    return 0

if __name__ == "__main__":
    raise SystemExit(main())
