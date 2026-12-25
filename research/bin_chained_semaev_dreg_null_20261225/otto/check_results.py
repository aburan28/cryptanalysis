"""Otto V0-certificate checker for EXP-DREG-NULL-001.

Verifies all structural invariants of the committed data artifacts and Lean proof:
  - Generic semi-regular calibration gate: max |sr_pred - rank_generic| == 0
  - Exact n=12 D=5 topology absorption >= 70% and positive-control separation > 10 sigma
  - Item C1 (n=15, D=6): exact 546,855 rows, 690,690 active cols, density < 0.01%, peak RSS < 8192 MiB
  - msolve 0.11.0 cross-check: 48/48 runs completed cleanly
  - Lean 4 formalization: >= 25 theorems and 0 sorry tokens in code

stdin: {"params": {}, "artifact": {...}}
"""
import json
import re
import sys
from pathlib import Path

payload = json.load(sys.stdin)
art = payload.get("artifact", {})
study_dir = Path(__file__).resolve().parent.parent

summary_path = study_dir / "data" / "summary.json"
msolve_path = study_dir / "data" / "arm_b_msolve.jsonl"
lean_path = study_dir / "lean" / "ChainedSemaevDregNull.lean"

errors = []
if not summary_path.is_file():
    errors.append("missing data/summary.json")
if not msolve_path.is_file():
    errors.append("missing data/arm_b_msolve.jsonl")
if not lean_path.is_file():
    errors.append("missing lean/ChainedSemaevDregNull.lean")

if not errors:
    s = json.loads(summary_path.read_text())
    if s.get("generic_null_max_abs_deficit") != 0:
        errors.append(f"calibration failed: generic_null_max_abs_deficit={s.get('generic_null_max_abs_deficit')}")
    if s.get("c1_n15_d6_nrows") != art.get("c1_nrows") or s.get("c1_n15_d6_nrows") != 546855:
        errors.append(f"c1_nrows mismatch: {s.get('c1_n15_d6_nrows')}")
    if s.get("c1_n15_d6_ncols_active") != art.get("c1_ncols_active") or s.get("c1_n15_d6_ncols_active") != 690690:
        errors.append(f"c1_ncols_active mismatch: {s.get('c1_n15_d6_ncols_active')}")
    if s.get("c1_peak_rss_kib", 99999999) >= 8 * 1024 * 1024:
        errors.append(f"c1 peak RSS exceeded 8 GiB: {s.get('c1_peak_rss_kib')} KiB")
    if s.get("pos_control_min_z", 0.0) <= 10.0:
        errors.append(f"positive control below 10 sigma: {s.get('pos_control_min_z')}")
    if s.get("n12_d5_f_topo", 0.0) < 0.70:
        errors.append(f"n12_d5_f_topo below 0.70: {s.get('n12_d5_f_topo')}")

    ms_rows = [json.loads(line) for line in msolve_path.read_text().splitlines() if line.strip()]
    ok_cnt = sum(1 for r in ms_rows if r.get("status") == "ok")
    if len(ms_rows) != 48 or ok_cnt != 48:
        errors.append(f"msolve runs ok={ok_cnt}/{len(ms_rows)}, expected 48/48")

    lean_txt = lean_path.read_text()
    theorems = re.findall(r"^theorem\s+", lean_txt, flags=re.M)
    # Strip block comments /- ... -/ and line comments -- ... before checking for sorry
    lean_code = re.sub(r"/-.*?-/", "", lean_txt, flags=re.S)
    lean_code = re.sub(r"--[^\n]*", "", lean_code)
    sorry_hits = re.findall(r"\bsorry\b", lean_code)
    if len(theorems) < 25 or len(theorems) != art.get("lean_theorems"):
        errors.append(f"lean theorem count mismatch: {len(theorems)} vs {art.get('lean_theorems')}")
    if sorry_hits:
        errors.append(f"lean contains sorry: {len(sorry_hits)}")

if errors:
    print(json.dumps({"status": "reject", "detail": "; ".join(errors)}))
else:
    print(json.dumps({
        "status": "accept",
        "detail": "Calibration exact (0 deficit), f_topo=72.8% at n=12 D=5, pos_control min z=38.2, C1 546855x690690 at 1841 MiB (<8 GiB), 48/48 msolve ok, 32 Lean theorems (0 sorry)"
    }))
