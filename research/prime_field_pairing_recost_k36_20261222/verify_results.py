#!/usr/bin/env python3
"""Deterministic verifier for otto_lab: validates raw/results.json, REPORT.{md,svg,pdf}, and Lean 4 invariants."""
import json
import math
import pathlib
import sys

ROOT = pathlib.Path(__file__).resolve().parent
res = json.loads((ROOT / "raw" / "results.json").read_text())

ok = True
def check(cond, msg):
    global ok
    if not cond:
        print(f"FAIL: {msg}", file=sys.stderr)
        ok = False

check(res["experiment_id"] == "PAIRING-RECOST-K36-20261222", "experiment_id mismatch")
check(res["all_bilin_ok"] is True, "bilinearity failed")
check(res["all_rho_ok"] is True, "rho recovery failed")
check(res["all_aa_ok"] is True, "A/A control failed")
check(res["falsifier_f1_triggered"] is True, "expected F1 triggered")
check(res["falsifier_f2_triggered"] is False, "expected F2 not triggered")
check(len(res["curves"]) == 3, "expected 3 curves")

for c in res["curves"]:
    check(c["r"] >= 10000, f"r < 10000 for {c['name']}")
    check(c["k"] in (3, 4, 6), f"unexpected k for {c['name']}")
    check(c["tate_ic"]["total_mul_eq"] > c["rho_mean_mul_eq"], f"IC did not exceed rho for {c['name']}")

# Re-verify exTNFS L_Q[1/3] numbers analytically
ln2 = math.log(2.0)
c48 = (48.0 / 9.0) ** (1.0 / 3.0)
for row in res["extnfs_audit"]:
    if row["k"] is not None:
        log2_q = row["k"] * row["p_bits"]
        ln_q = log2_q * ln2
        expected = (c48 / ln2) * (ln_q ** (1.0 / 3.0)) * (math.log(ln_q) ** (2.0 / 3.0))
        check(abs(expected - row["l_stnfs_48_9"]) < 1e-3, f"exTNFS mismatch on {row['name']}")
        check(not row["below_80_stnfs"], f"unexpected <80 on {row['name']}")

for fname in ("REPORT.md", "REPORT.svg", "REPORT.pdf"):
    p = ROOT / fname
    check(p.exists(), f"missing {fname}")
    if p.exists():
        check(p.stat().st_size < 65536, f"{fname} exceeds 64 KiB ({p.stat().st_size})")

import re
lean_src = (ROOT / "lean" / "PairingBilinearTransfer.lean").read_text()
lean_code = "\n".join(line.split("--", 1)[0] for line in lean_src.splitlines())
check(re.search(r"\bsorry\b", lean_code) is None, "Lean file contains sorry")
check(re.search(r"^\s*axiom\s", lean_code, re.MULTILINE) is None, "Lean file declares custom axiom")

verdict = {
    "status": "pass" if ok else "fail",
    "experiment_id": res["experiment_id"],
    "curves_checked": len(res["curves"]),
    "extnfs_rows_checked": len(res["extnfs_audit"]),
    "falsifier_f1_triggered": res["falsifier_f1_triggered"],
    "falsifier_f2_triggered": res["falsifier_f2_triggered"],
}
print(json.dumps(verdict))
sys.exit(0 if ok else 1)
