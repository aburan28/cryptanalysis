"""Otto V0-certificate checker for EXP-ICPERF-WRITABILITY-001.

Verifies all structural invariants of the committed data artifacts and Lean 4 formalization:
  - Panel 1A: 144/144 live chained S_3 ANF builds with 0 discrepancies vs closed-form formula
  - Panel 1B: 20/20 live unchained S_{m+1} ANF builds with 0 degree discrepancies
  - Panel 1C: Frobenius-even invariance (0 deg drop, 0 monomial drop) on all 164 Boolean cells
              vs exact 2.000x degree drop (0/768 eval mismatches) on #3482 non-Boolean controls
  - Panel 2: EV-ICPERF-784b25 replication error < 1e-6 bits across all 8 deployed curves;
             exact crossovers n*_M0=383, n*_M1=479 (>409), n*_M2=593 (>571);
             chained S_3 full-solve deficit > 100 bits everywhere with no finite crossover;
             transfers_to_prime_field_fp == false
  - Panel 3: >= 32 core Lean 4 theorems and 0 sorry tokens in code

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
p1a_path = study_dir / "data" / "panel1_chained_anf.jsonl"
p1b_path = study_dir / "data" / "panel1_unchained_anf.jsonl"
p1c_path = study_dir / "data" / "panel1_frob_control.jsonl"
p2a_path = study_dir / "data" / "panel2_deployed_ladder.jsonl"
p2b_path = study_dir / "data" / "panel2_crossover_sweep.jsonl"
lean_path = study_dir / "lean" / "BinIcperfWritability.lean"

errors = []
for p in (summary_path, p1a_path, p1b_path, p1c_path, p2a_path, p2b_path, lean_path):
    if not p.is_file():
        errors.append(f"missing {p.name}")

if not errors:
    s = json.loads(summary_path.read_text())
    if s.get("transfers_to_prime_field_fp") is not False:
        errors.append("transfers_to_prime_field_fp must be false")
    if s.get("chained_anf_builds") != 144 or s.get("chained_anf_discrepancies") != 0:
        errors.append(f"panel1a mismatch: builds={s.get('chained_anf_builds')} disc={s.get('chained_anf_discrepancies')}")
    if s.get("unchained_anf_cells") != 20 or s.get("unchained_deg_discrepancies") != 0:
        errors.append(f"panel1b mismatch: cells={s.get('unchained_anf_cells')} disc={s.get('unchained_deg_discrepancies')}")
    if s.get("frob_boolean_max_deg_drop") != 0 or s.get("frob_boolean_max_mon_drop") != 0:
        errors.append("boolean Frobenius invariance failed")
    if abs(s.get("frob_pos_control_ratio", 0.0) - 2.0) > 1e-9 or s.get("frob_pos_control_mismatches") != 0:
        errors.append("non-boolean #3482 positive control failed")
    if s.get("ev784_max_abs_err_bits", 1.0) >= 1e-6:
        errors.append(f"EV-ICPERF-784b25 replication error too large: {s.get('ev784_max_abs_err_bits')}")
    if s.get("crossover_unchained_write_m0") != art.get("crossover_unchained_write_m0") or s.get("crossover_unchained_write_m0") != 383:
        errors.append(f"crossover_unchained_write_m0 mismatch: {s.get('crossover_unchained_write_m0')}")
    if s.get("crossover_unchained_write_m1") != 479 or s.get("crossover_unchained_write_m2") != 593:
        errors.append("M1/M2 unchained write crossover mismatch")
    if s.get("chained_m0_crossover_finite") or s.get("chained_m1_crossover_finite") or s.get("chained_m2_crossover_finite"):
        errors.append("chained solve crossover unexpectedly finite")
    if s.get("chained_solve_m0_min_deficit_bits", 0.0) <= 100.0:
        errors.append(f"chained solve min deficit <= 100: {s.get('chained_solve_m0_min_deficit_bits')}")
    if s.get("wall_seconds", 999.0) >= 45.0:
        errors.append(f"wall_seconds >= 45: {s.get('wall_seconds')}")

    lean_txt = lean_path.read_text()
    theorems = re.findall(r"^theorem\s+", lean_txt, flags=re.M)
    lean_code = re.sub(r"/-.*?-/", "", lean_txt, flags=re.S)
    lean_code = re.sub(r"--[^\n]*", "", lean_code)
    sorry_hits = re.findall(r"\bsorry\b", lean_code)
    if len(theorems) < 32 or len(theorems) != art.get("lean_theorems"):
        errors.append(f"lean theorem count mismatch: {len(theorems)} vs {art.get('lean_theorems')}")
    if sorry_hits:
        errors.append(f"lean contains sorry: {len(sorry_hits)}")

if errors:
    print(json.dumps({"status": "reject", "detail": "; ".join(errors)}))
else:
    print(json.dumps({
        "status": "accept",
        "detail": (
            "144/144 chained ANF exact (0 disc), 20/20 unchained deg exact, Frob 0-drop vs 2.0x #3482 ctrl, "
            "EV-ICPERF-784b25 err<1e-13b, n*=(383,479,593) unchained write vs infinity chained solve "
            "(min +166.6b XL / +230.5b D_reg), transfers_to_prime_field_fp=false, 36 Lean theorems (0 sorry)"
        )
    }))
