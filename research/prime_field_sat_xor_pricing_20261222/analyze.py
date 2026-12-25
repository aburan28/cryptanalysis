#!/usr/bin/env python3
"""Statistical analysis and falsifier evaluation for SAT-XOR-PDP-PRICING-20261222."""

from __future__ import annotations

import json
import math
import statistics
from pathlib import Path

import numpy as np

EXP_DIR = Path(__file__).resolve().parent
DATA_DIR = EXP_DIR / "data"
SEEDS_PATH = EXP_DIR / "SEEDS.json"


def enc_ops_mitm(m: int, v: int) -> int:
    pair_cnt = v * (v + 1) // 2
    if m == 2:
        return pair_cnt
    if m == 3:
        return pair_cnt + v
    if m == 4:
        return 2 * pair_cnt
    raise ValueError(f"unsupported m={m}")


def ols_slope(x: np.ndarray, y: np.ndarray) -> tuple[float, float, float]:
    x_mean = float(np.mean(x))
    y_mean = float(np.mean(y))
    dx = x - x_mean
    dy = y - y_mean
    denom = float(np.dot(dx, dx))
    if denom == 0.0:
        return 0.0, y_mean, 0.0
    slope = float(np.dot(dx, dy) / denom)
    intercept = y_mean - slope * x_mean
    y_hat = slope * x + intercept
    ss_res = float(np.sum((y - y_hat) ** 2))
    ss_tot = float(np.sum(dy ** 2))
    r2 = 1.0 - ss_res / ss_tot if ss_tot > 0 else 0.0
    return slope, intercept, r2


def bootstrap_alpha(
    vs: list[int],
    confs: list[int],
    rng: np.random.Generator,
    resamples: int,
) -> dict:
    x = np.log2(np.array(vs, dtype=np.float64))
    y = np.log2(np.array(confs, dtype=np.float64) + 1.0)
    slope, intercept, r2 = ols_slope(x, y)
    n = len(x)
    boots = np.empty(resamples, dtype=np.float64)
    for i in range(resamples):
        idx = rng.integers(0, n, size=n)
        bs, _, _ = ols_slope(x[idx], y[idx])
        boots[i] = bs
    lo, hi = np.quantile(boots, [0.025, 0.975])
    return {
        "n": n,
        "alpha": float(slope),
        "intercept": float(intercept),
        "r2": float(r2),
        "ci_low": float(lo),
        "ci_high": float(hi),
    }


def load_jsonl(path: Path) -> list[dict]:
    if not path.exists():
        return []
    return [json.loads(line) for line in path.read_text().splitlines() if line.strip()]


def main() -> None:
    cfg = json.loads(SEEDS_PATH.read_text())
    calib = json.loads((DATA_DIR / "calibration.json").read_text())
    mitm = load_jsonl(DATA_DIR / "results_mitm.jsonl")
    aa = load_jsonl(DATA_DIR / "results_aa.jsonl")
    bb = load_jsonl(DATA_DIR / "results_bitblast.jsonl")
    ms = load_jsonl(DATA_DIR / "results_msolve.jsonl")

    jac_ns = calib["ec_calib"]["mean_ns_per_ec_add_jacobian"]
    aff_ns = calib["ec_calib"]["mean_ns_per_ec_add_affine"]
    startup_ns = {s: calib["startup_ns"][s]["median_ns"] for s in ("cadical", "kissat")}

    # Host-calibrated ns/conflict and ns/propagation (aggregate startup-subtracted)
    # Computed separately on bitblast (large steady-state instances, minimal startup distortion)
    # and on mitm (full grid).
    host_rates = {}
    for label, rows in [("mitm", mitm), ("bitblast", bb)]:
        host_rates[label] = {}
        for solver in ("cadical", "kissat"):
            sub = [r for r in rows if r["solver"] == solver and r["status"] == "solved"]
            sum_net_ns = sum(max(0.0, r["wall_ns"] - startup_ns[solver]) for r in sub)
            sum_raw_ns = sum(r["wall_ns"] for r in sub)
            sum_conf = sum(r["conflicts"] for r in sub)
            sum_prop = sum(r["propagations"] for r in sub)
            ns_per_conf_net = sum_net_ns / sum_conf if sum_conf > 0 else float("inf")
            ns_per_prop_net = sum_net_ns / sum_prop if sum_prop > 0 else float("inf")
            ns_per_conf_raw = sum_raw_ns / sum_conf if sum_conf > 0 else float("inf")
            host_rates[label][solver] = {
                "solved_n": len(sub),
                "total_conflicts": sum_conf,
                "total_propagations": sum_prop,
                "ns_per_conflict_net": ns_per_conf_net,
                "ns_per_conflict_raw": ns_per_conf_raw,
                "ns_per_propagation_net": ns_per_prop_net,
                "gae_per_conflict_jac": ns_per_conf_net / jac_ns,
                "gae_per_conflict_aff": ns_per_conf_net / aff_ns,
                "gae_per_prop_jac": ns_per_prop_net / jac_ns,
            }

    # Exact parity summary
    mitm_solved = [r for r in mitm if r["status"] == "solved"]
    mitm_timeouts = [r for r in mitm if r["status"] == "timeout"]
    mitm_parity_ok = sum(1 for r in mitm_solved if r["parity_ok"] is True)

    bb_solved = [r for r in bb if r["status"] == "solved"]
    bb_timeouts = [r for r in bb if r["status"] == "timeout"]
    bb_parity_ok = sum(1 for r in bb_solved if r["parity_ok"] is True)

    # A/A control summary
    mitm_idx = {(r["solver"], r["id"]): r for r in mitm}
    aa_checks = {}
    for solver in ("cadical", "kissat"):
        conf_diffs = []
        time_ratios = []
        for r in aa:
            if r["solver"] != solver or r["status"] != "solved":
                continue
            orig = mitm_idx.get((solver, r["id"]))
            if orig and orig["status"] == "solved":
                conf_diffs.append(abs(r["conflicts"] - orig["conflicts"]))
                if orig["wall_ns"] > 0:
                    time_ratios.append(r["wall_ns"] / orig["wall_ns"])
        aa_checks[solver] = {
            "n": len(conf_diffs),
            "max_conflict_diff": max(conf_diffs) if conf_diffs else None,
            "zero_conflict_drift_frac": (sum(1 for d in conf_diffs if d == 0) / len(conf_diffs)) if conf_diffs else None,
            "median_wall_ratio": statistics.median(time_ratios) if time_ratios else None,
        }

    # Repricing table across (solver, m, v) on MITM grid
    repricing = []
    falsifier_cost_hits = []
    for solver in ("cadical", "kissat"):
        w_host = host_rates["mitm"][solver]["gae_per_conflict_jac"]
        w_host_prop = host_rates["mitm"][solver]["gae_per_prop_jac"]
        for m in cfg["arities"]:
            for v in cfg["factor_base_sizes"]:
                sub = [r for r in mitm if r["solver"] == solver and r["m"] == m and r["v"] == v and r["status"] == "solved"]
                if not sub:
                    continue
                c_enum = sub[0]["c_enum"]
                c_enc = enc_ops_mitm(m, v)
                confs = [r["conflicts"] for r in sub]
                props = [r["propagations"] for r in sub]
                wall_ratios = [max(0.0, r["wall_ns"] - startup_ns[solver]) / jac_ns for r in sub]
                calls = [m if r["ground_truth_sat"] else 1 for r in sub]

                def agg_cost(w_conf: float, w_prop: float = 0.0, include_enc: bool = False) -> tuple[float, float]:
                    vals = [
                        c + (c_enc if include_enc else 0) + w_conf * cf + w_prop * pr
                        for c, cf, pr in zip(calls, confs, props)
                    ]
                    return float(statistics.mean(vals)), float(statistics.median(vals))

                c0_mean, c0_med = agg_cost(0.0)
                c01_mean, c01_med = agg_cost(0.1)
                c1_mean, c1_med = agg_cost(1.0)
                ch_mean, ch_med = agg_cost(w_host)
                cp_mean, cp_med = agg_cost(0.0, w_host_prop)
                ch_enc_mean, ch_enc_med = agg_cost(w_host, include_enc=True)
                wt_mean = float(statistics.mean(wall_ratios))
                wt_med = float(statistics.median(wall_ratios))

                beats_enum = (m in (3, 4)) and (v >= 12) and (ch_mean < c_enum or ch_med < c_enum)
                if beats_enum:
                    falsifier_cost_hits.append((solver, m, v, ch_mean, ch_med, c_enum))

                repricing.append({
                    "solver": solver,
                    "m": m,
                    "v": v,
                    "n": len(sub),
                    "c_enum": c_enum,
                    "c_enc_mitm": c_enc,
                    "mean_conflicts": float(statistics.mean(confs)),
                    "median_conflicts": float(statistics.median(confs)),
                    "mean_props": float(statistics.mean(props)),
                    "cost_w0_mean": c0_mean,
                    "cost_w0_med": c0_med,
                    "cost_w01_mean": c01_mean,
                    "cost_w01_med": c01_med,
                    "cost_w1_mean": c1_mean,
                    "cost_w1_med": c1_med,
                    "cost_whost_mean": ch_mean,
                    "cost_whost_med": ch_med,
                    "cost_wprop_mean": cp_mean,
                    "cost_wprop_med": cp_med,
                    "cost_whost_incl_enc_mean": ch_enc_mean,
                    "cost_whost_incl_enc_med": ch_enc_med,
                    "wall_ratio_jac_mean": wt_mean,
                    "wall_ratio_jac_med": wt_med,
                    "whost_ratio_to_enum_mean": ch_mean / c_enum,
                    "whost_ratio_to_enum_med": ch_med / c_enum,
                    "beats_enum_at_whost": beats_enum,
                })

    # OLS alpha(m) bootstrap fits (pooled across p, and UNSAT-only)
    rng = np.random.default_rng(cfg["bootstrap_seed"])
    alpha_fits = {}
    falsifier_alpha_hits = []
    for solver in ("cadical", "kissat"):
        alpha_fits[solver] = {}
        for m in cfg["arities"]:
            sub_all = [r for r in mitm if r["solver"] == solver and r["m"] == m and r["status"] == "solved"]
            sub_unsat = [r for r in sub_all if not r["ground_truth_sat"]]
            fit_all = bootstrap_alpha(
                [r["v"] for r in sub_all],
                [r["conflicts"] for r in sub_all],
                rng,
                cfg["bootstrap_resamples"],
            )
            fit_unsat = bootstrap_alpha(
                [r["v"] for r in sub_unsat],
                [r["conflicts"] for r in sub_unsat],
                rng,
                cfg["bootstrap_resamples"],
            )
            # Also propagation exponent for reference
            fit_prop_all = bootstrap_alpha(
                [r["v"] for r in sub_all],
                [r["propagations"] for r in sub_all],
                rng,
                cfg["bootstrap_resamples"],
            )
            hit = (m in (3, 4)) and (fit_all["ci_high"] < (m - 1))
            if hit:
                falsifier_alpha_hits.append((solver, m, fit_all["alpha"], fit_all["ci_high"], m - 1))
            alpha_fits[solver][str(m)] = {
                "target_m_minus_1": m - 1,
                "all": fit_all,
                "unsat_only": fit_unsat,
                "prop_all": fit_prop_all,
                "beats_m_minus_1_ci": hit,
            }

    # Check falsifier condition 1: >= 2 factor-base sizes with |V| >= 12 for a given (solver, m in {3,4})
    cost_falsifier_by_sm = {}
    for solver in ("cadical", "kissat"):
        for m in (3, 4):
            hits = [h for h in falsifier_cost_hits if h[0] == solver and h[1] == m]
            cost_falsifier_by_sm[f"{solver}_m{m}"] = len(hits) >= 2
    cost_falsifier_triggered = any(cost_falsifier_by_sm.values())
    alpha_falsifier_triggered = len(falsifier_alpha_hits) > 0

    # Bitblast summary
    bb_summary = []
    for solver in ("cadical", "kissat"):
        for m in (2, 3, 4):
            sub = [r for r in bb if r["solver"] == solver and r["m"] == m]
            solved = [r for r in sub if r["status"] == "solved"]
            timeouts = [r for r in sub if r["status"] == "timeout"]
            bb_summary.append({
                "solver": solver,
                "m": m,
                "total": len(sub),
                "solved": len(solved),
                "timeouts": len(timeouts),
                "median_conflicts": float(statistics.median([r["conflicts"] for r in solved])) if solved else None,
                "median_wall_ms": float(statistics.median([r["wall_ns"] / 1e6 for r in solved])) if solved else None,
                "mean_num_vars": float(statistics.mean([r["num_vars"] for r in sub])) if sub else None,
                "mean_num_clauses": float(statistics.mean([r["num_clauses"] for r in sub])) if sub else None,
            })

    # msolve summary
    ms_summary = []
    for m in (2, 3):
        sub = [r for r in ms if r["m"] == m]
        solved = [r for r in sub if r["status"] == "solved"]
        timeouts = [r for r in sub if r["status"] == "timeout"]
        ms_summary.append({
            "m": m,
            "total": len(sub),
            "solved": len(solved),
            "timeouts": len(timeouts),
            "median_wall_ms": float(statistics.median([r["wall_ns"] / 1e6 for r in solved])) if solved else None,
            "median_wall_ratio_jac": float(statistics.median([r["wall_ns"] / jac_ns for r in solved])) if solved else None,
        })

    # Overall verdict
    if cost_falsifier_triggered:
        verdict = "FALSIFIED_BY_HOST_PRICED_COST"
    elif alpha_falsifier_triggered:
        verdict = "ALPHA_SUB_ENUM_ON_MITM_TABLE_BUT_HOST_PRICED_COST_DOMINATED"
    else:
        verdict = "CONFIRMED_NO_SAT_ADVANTAGE"

    summary = {
        "experiment_id": cfg["experiment_id"],
        "verdict": verdict,
        "cost_falsifier_triggered": cost_falsifier_triggered,
        "cost_falsifier_by_sm": cost_falsifier_by_sm,
        "alpha_falsifier_triggered": alpha_falsifier_triggered,
        "falsifier_alpha_hits": [
            {"solver": s, "m": m, "alpha": a, "ci_high": hi, "target": t}
            for s, m, a, hi, t in falsifier_alpha_hits
        ],
        "ec_calib": calib["ec_calib"],
        "startup_ns": calib["startup_ns"],
        "versions": calib["versions"],
        "host_rates": host_rates,
        "parity": {
            "mitm_total": len(mitm),
            "mitm_solved": len(mitm_solved),
            "mitm_timeouts": len(mitm_timeouts),
            "mitm_parity_ok": mitm_parity_ok,
            "mitm_parity_pct": 100.0 * mitm_parity_ok / len(mitm_solved) if mitm_solved else 0.0,
            "bitblast_total": len(bb),
            "bitblast_solved": len(bb_solved),
            "bitblast_timeouts": len(bb_timeouts),
            "bitblast_parity_ok": bb_parity_ok,
            "bitblast_parity_pct": 100.0 * bb_parity_ok / len(bb_solved) if bb_solved else 0.0,
        },
        "aa_control": aa_checks,
        "repricing": repricing,
        "alpha_fits": alpha_fits,
        "bitblast_summary": bb_summary,
        "msolve_summary": ms_summary,
    }

    (DATA_DIR / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(f"[analyze] verdict={verdict} cost_falsifier={cost_falsifier_triggered} alpha_falsifier={alpha_falsifier_triggered}")
    for solver in ("cadical", "kissat"):
        hr = host_rates["mitm"][solver]
        print(
            f"  [rate/mitm] {solver:7s}: {hr['ns_per_conflict_net']:.1f} ns/conf "
            f"({hr['gae_per_conflict_jac']:.1f} Jac-GAE/conf, {hr['gae_per_conflict_aff']:.1f} Aff-GAE/conf), "
            f"{hr['ns_per_propagation_net']:.1f} ns/prop ({hr['gae_per_prop_jac']:.2f} Jac-GAE/prop)"
        )
        for m in ("2", "3", "4"):
            af = alpha_fits[solver][m]["all"]
            print(
                f"  [alpha] {solver:7s} m={m}: {af['alpha']:.3f} [{af['ci_low']:.3f}, {af['ci_high']:.3f}] "
                f"R2={af['r2']:.3f} vs m-1={int(m)-1}"
            )


if __name__ == "__main__":
    main()
