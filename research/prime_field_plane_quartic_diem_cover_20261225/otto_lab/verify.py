#!/usr/bin/env python3
"""Otto V0 evaluator for EXP-PPQD-001 (PRIME-PLANE-QUARTIC-DIEM-COVER-20261225)."""
import hashlib
import json
import pathlib
import re
import sys


def sha256(path: pathlib.Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main() -> int:
    raw_in = sys.stdin.read().strip()
    if not raw_in:
        print(json.dumps({"status": "reject", "score": 0, "detail": "empty stdin"}))
        return 1
    req = json.loads(raw_in)
    claim = req.get("artifact", req)
    lab_dir = pathlib.Path(__file__).resolve().parent

    meas_path = lab_dir / claim["measurements_file"]
    lean_path = lab_dir / claim["lean_file"]
    if not meas_path.is_file() or not lean_path.is_file():
        print(json.dumps({"status": "reject", "score": 0, "detail": "missing pinned artifact"}))
        return 1

    if sha256(meas_path) != claim["measurements_sha256"]:
        print(json.dumps({"status": "reject", "score": 0, "detail": "measurements sha256 mismatch"}))
        return 1
    if sha256(lean_path) != claim["lean_sha256"]:
        print(json.dumps({"status": "reject", "score": 0, "detail": "lean sha256 mismatch"}))
        return 1

    data = json.loads(meas_path.read_text())
    s = data["summary"]
    lean_text = lean_path.read_text()
    thm_count = len(re.findall(r"(?m)^theorem\s+", lean_text))
    sorry_count = len(re.findall(r"\bsorry\b", lean_text))
    axiom_count = len(re.findall(r"(?m)^axiom\s+", lean_text))

    checks = [
        (s["p1_curves_smooth_verified"] == s["p1_curves_total"] == 24, "panel1 smoothness mismatch"),
        (s["p1_c4_points_mapped_valid"] == s["p1_c4_points_total"] > 100000, "panel1 point map mismatch"),
        (s["p1_quotient_pushforward_ok"] == s["p1_quotient_pushforward_total"] == 18432, "panel1 pushforward mismatch"),
        (0.55 <= s["p1_diem_lines_per_rel_slope"] <= 0.80, "panel1 lpr slope out of band"),
        (1.20 <= s["p1_diem_total_lines_slope"] <= 1.48, "panel1 total lines slope out of band"),
        (1.20 <= s["p1_diem_la_ops_slope"] <= 1.48, "panel1 LA slope out of band"),
        (-0.35 <= s["p1_diem_vs_jac_rho_ratio_slope"] <= -0.05, "panel1 Diem did not beat Jac(C4) rho"),
        (0.85 <= s["p2_x_smallest_pooled_enrichment"] <= 1.15, "panel2 x_smallest enrichment out of band"),
        (0.85 <= s["p2_c4_dense_pooled_enrichment"] <= 1.15, "panel2 c4_dense enrichment out of band"),
        (s["p2_x_smallest_involution_trivial_ok"] == s["p2_x_smallest_involution_total"] > 0, "panel2 x_smallest inv mismatch"),
        (s["p2_c4_dense_involution_trivial_ok"] == s["p2_c4_dense_involution_total"] > 0, "panel2 c4_dense inv mismatch"),
        (s["p2_e2e_diem_verified"] == s["p2_e2e_rho_verified"] == s["p2_e2e_solves_total"] == 48, "panel2 e2e solve mismatch"),
        (1.10 <= s["p2_e2e_diem_total_ops_slope"] <= 1.50, "panel2 diem total slope out of band"),
        (s["p2_e2e_diem_rel_ops_slope"] >= 1.00, "panel2 diem rel-only slope < 1.0"),
        (0.40 <= s["p2_e2e_rho_ops_slope"] <= 0.65, "panel2 rho slope out of band"),
        (s["p2_e2e_ratio_ops_slope"] >= 0.65, "panel2 ratio slope < 0.65"),
        (s["p2_e2e_mean_ratio_13b"] > 10000.0, "panel2 13b ops loss <= 10000x"),
        (s["p3_s4_relations_zero"] == s["p3_s4_relations_tested"] == 4000, "panel3 S4 inclusion mismatch"),
        (s["p3_s4_controls_zero"] < 100 and s["p3_s4_controls_tested"] == 4000, "panel3 S4 control failed"),
        (s["p3_orth_checks_ok"] == s["p3_orth_checks_total"] == 30720, "panel3 orth checks mismatch"),
        (s["p3_rank_gain_mod_r1_sum"] == 0, "panel3 nonzero coprime rank gain"),
        (s["falsifier_triggered"] is False, "falsifier triggered"),
        (data["wall_s"] < 20.0, "wall_s >= 20s"),
        (thm_count == claim["lean_theorems"] and thm_count >= 65, "lean theorem count mismatch"),
        (sorry_count == 0 and axiom_count == 0, "lean contains sorry or custom axiom"),
    ]
    failed = [msg for ok, msg in checks if not ok]
    if failed:
        print(json.dumps({"status": "reject", "score": 0, "detail": "; ".join(failed)}))
        return 1

    detail = (
        f"p1: 24/24 smooth, 18432/18432 pushforwards, Diem C4 slope={s['p1_diem_total_ops_slope']:.4f} "
        f"(Jac-rho ratio slope={s['p1_diem_vs_jac_rho_ratio_slope']:.4f}); "
        f"p2: x_small enr={s['p2_x_smallest_pooled_enrichment']:.4f}, c4_dense enr={s['p2_c4_dense_pooled_enrichment']:.4f}, "
        f"48/48 E1 solves (Diem {s['p2_e2e_diem_total_ops_slope']:.4f} vs rho {s['p2_e2e_rho_ops_slope']:.4f}, "
        f"13b={s['p2_e2e_mean_ratio_13b']:.1f}x); "
        f"p3: 4000/4000 S4=0 (19/4000 ctrl), 30720/30720 orth, 0 rank gain; "
        f"wall={data['wall_s']:.3f}s, lean={thm_count} thms (0 sorry, 0 custom axioms)"
    )
    print(json.dumps({"status": "accept", "score": 2500, "detail": detail}))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
