#!/usr/bin/env python3
"""Orchestrate SAT-XOR-PDP-PRICING-20261222 end-to-end.

Runs:
1. Host EC microbenchmark calibration (Rust --release).
2. Empty-CNF process startup baseline probes for cadical and kissat.
3. Full 1,080-instance MITM-table CNF panel across m in {2,3,4},
   p in {4099,16411,65537}, |V| in {6,8,12,16} (15 SAT + 15 UNSAT per cell).
4. Stratified bit-blasted EC-PDP CNF panel (no lookup tables).
5. Stratified msolve F4 algebraic comparator panel (m in {2,3}).
6. A/A replicate control (duplicate subset confirming conflict & timing stability).
7. Exact SAT/UNSAT parity check against Rust exhaustive S_m enumeration.
"""

from __future__ import annotations

import json
import os
import re
import statistics
import subprocess
import tempfile
import time
from pathlib import Path

EXP_DIR = Path(__file__).resolve().parent
DATA_DIR = EXP_DIR / "data"
SEEDS_PATH = EXP_DIR / "SEEDS.json"
RUST_BIN = EXP_DIR / "native" / "target" / "release" / "sat_xor_pdp_pricing"


def parse_solver_output(solver_name: str, stdout: str) -> dict:
    sat = None
    if "s SATISFIABLE" in stdout:
        sat = True
    elif "s UNSATISFIABLE" in stdout:
        sat = False

    m_conf = re.search(r"c conflicts:\s+(\d+)", stdout)
    m_dec = re.search(r"c decisions:\s+(\d+)", stdout)
    m_prop = re.search(r"c propagations:\s+(\d+)", stdout)
    conflicts = int(m_conf.group(1)) if m_conf else (0 if sat is not None else None)
    decisions = int(m_dec.group(1)) if m_dec else (0 if sat is not None else None)
    propagations = int(m_prop.group(1)) if m_prop else (0 if sat is not None else None)

    reported_sec = None
    if solver_name == "cadical":
        m_t = re.search(r"c total real time since initialization:\s+([0-9.]+)\s+seconds", stdout)
        if m_t:
            reported_sec = float(m_t.group(1))
    else:
        m_t = re.search(r"c process-time:\s+([0-9.]+)\s+seconds", stdout)
        if m_t:
            reported_sec = float(m_t.group(1))

    return {
        "sat": sat,
        "conflicts": conflicts,
        "decisions": decisions,
        "propagations": propagations,
        "reported_sec": reported_sec,
    }


def measure_startup_ns(solver_path: str, runs: int) -> dict:
    with tempfile.NamedTemporaryFile("w", suffix=".cnf", delete=False) as tf:
        tf.write("p cnf 1 1\n1 0\n")
        tmp_path = tf.name
    try:
        samples = []
        for _ in range(runs):
            t0 = time.perf_counter_ns()
            subprocess.run([solver_path, tmp_path], capture_output=True, text=True, check=False)
            samples.append(time.perf_counter_ns() - t0)
        return {
            "runs": runs,
            "median_ns": statistics.median(samples),
            "mean_ns": statistics.mean(samples),
            "min_ns": min(samples),
            "max_ns": max(samples),
        }
    finally:
        os.unlink(tmp_path)


def run_solver_on_cnf(solver_name: str, solver_path: str, cnf_path: str, timeout_sec: float) -> dict:
    t0 = time.perf_counter_ns()
    try:
        proc = subprocess.run(
            [solver_path, cnf_path],
            capture_output=True,
            text=True,
            timeout=timeout_sec,
            check=False,
        )
        wall_ns = time.perf_counter_ns() - t0
        parsed = parse_solver_output(solver_name, proc.stdout)
        status = "solved" if parsed["sat"] is not None else "error"
        return {
            "status": status,
            "wall_ns": wall_ns,
            "returncode": proc.returncode,
            **parsed,
        }
    except subprocess.TimeoutExpired:
        wall_ns = time.perf_counter_ns() - t0
        return {
            "status": "timeout",
            "wall_ns": wall_ns,
            "returncode": None,
            "sat": None,
            "conflicts": None,
            "decisions": None,
            "propagations": None,
            "reported_sec": None,
        }


def run_msolve(msolve_path: str, ms_path: str, timeout_sec: float) -> dict:
    t0 = time.perf_counter_ns()
    try:
        proc = subprocess.run(
            [msolve_path, "-f", ms_path, "-v", "1", "-P", "2"],
            capture_output=True,
            text=True,
            timeout=timeout_sec,
            check=False,
        )
        wall_ns = time.perf_counter_ns() - t0
        out = proc.stdout + "\n" + proc.stderr
        m_el = re.search(r"overall\(elapsed\)\s+([0-9.]+)\s+sec", out)
        m_cpu = re.search(r"overall\(cpu\)\s+([0-9.]+)\s+sec", out)
        return {
            "status": "solved" if proc.returncode == 0 else "error",
            "wall_ns": wall_ns,
            "returncode": proc.returncode,
            "elapsed_sec": float(m_el.group(1)) if m_el else None,
            "cpu_sec": float(m_cpu.group(1)) if m_cpu else None,
        }
    except subprocess.TimeoutExpired:
        wall_ns = time.perf_counter_ns() - t0
        return {
            "status": "timeout",
            "wall_ns": wall_ns,
            "returncode": None,
            "elapsed_sec": None,
            "cpu_sec": None,
        }


def get_tool_version(cmd: list[str]) -> str:
    try:
        p = subprocess.run(cmd, capture_output=True, text=True, check=False)
        txt = (p.stdout + "\n" + p.stderr).strip().splitlines()
        return txt[0] if txt else "unknown"
    except OSError:
        return "missing"


def main() -> None:
    cfg = json.loads(SEEDS_PATH.read_text())
    DATA_DIR.mkdir(parents=True, exist_ok=True)

    # 1. Host EC calibration
    primes_csv = ",".join(str(p) for p in cfg["primes"])
    calib_proc = subprocess.run(
        [
            str(RUST_BIN),
            "calib",
            "--primes", primes_csv,
            "--warmup", str(cfg["ec_calib_warmup_iters"]),
            "--iters", str(cfg["ec_calib_measure_iters"]),
            "--seed", str(cfg["master_seed"]),
        ],
        capture_output=True,
        text=True,
        check=True,
    )
    ec_calib = json.loads(calib_proc.stdout.strip())

    # 2. Solver versions & startup probes
    cadical_path = cfg["solvers"]["cadical"]
    kissat_path = cfg["solvers"]["kissat"]
    msolve_path = cfg["solvers"]["msolve"]

    startup = {
        "cadical": measure_startup_ns(cadical_path, cfg["startup_probe_runs"]),
        "kissat": measure_startup_ns(kissat_path, cfg["startup_probe_runs"]),
    }

    versions = {
        "cadical": get_tool_version([cadical_path, "--version"]),
        "kissat": get_tool_version([kissat_path, "--version"]),
        "msolve": get_tool_version([msolve_path, "-h"]),
    }

    calib_out = {
        "experiment_id": cfg["experiment_id"],
        "timestamp_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "ec_calib": ec_calib,
        "startup_ns": startup,
        "versions": versions,
    }
    (DATA_DIR / "calibration.json").write_text(json.dumps(calib_out, indent=2) + "\n")
    print(
        f"[calib] Jac EC add = {ec_calib['mean_ns_per_ec_add_jacobian']:.2f} ns, "
        f"Affine EC add = {ec_calib['mean_ns_per_ec_add_affine']:.2f} ns, "
        f"cadical startup = {startup['cadical']['median_ns']/1e6:.3f} ms, "
        f"kissat startup = {startup['kissat']['median_ns']/1e6:.3f} ms",
        flush=True,
    )

    with tempfile.TemporaryDirectory(prefix="sat_xor_pdp_") as tmpdir:
        tmp = Path(tmpdir)

        # 3. Generate & run full 1,080-instance MITM grid
        mitm_dir = tmp / "mitm"
        subprocess.run(
            [
                str(RUST_BIN),
                "generate",
                "--out", str(mitm_dir),
                "--encoding", "mitm",
                "--seed", str(cfg["master_seed"]),
                "--primes", primes_csv,
                "--arities", ",".join(str(m) for m in cfg["arities"]),
                "--fb-sizes", ",".join(str(v) for v in cfg["factor_base_sizes"]),
                "--sat-per-cell", str(cfg["sat_per_cell"]),
                "--unsat-per-cell", str(cfg["unsat_per_cell"]),
                "--msolve-per-cell", str(cfg["msolve_sample_per_cell"]),
            ],
            check=True,
            capture_output=True,
            text=True,
        )
        manifest = [json.loads(line) for line in (mitm_dir / "manifest.jsonl").read_text().splitlines() if line.strip()]
        print(f"[mitm] generated {len(manifest)} instances", flush=True)

        mitm_results_path = DATA_DIR / "results_mitm.jsonl"
        mismatches = 0
        msolve_results_path = DATA_DIR / "results_msolve.jsonl"

        with mitm_results_path.open("w") as f_out, msolve_results_path.open("w") as f_ms:
            for idx, inst in enumerate(manifest):
                for solver_name, solver_path in [("cadical", cadical_path), ("kissat", kissat_path)]:
                    res = run_solver_on_cnf(solver_name, solver_path, inst["cnf_path"], cfg["solver_timeout_sec"])
                    parity_ok = (res["sat"] == inst["ground_truth_sat"]) if res["status"] == "solved" else None
                    if parity_ok is False:
                        mismatches += 1
                    row = {
                        "encoding": "mitm",
                        "solver": solver_name,
                        "id": inst["id"],
                        "m": inst["m"],
                        "p": inst["p"],
                        "v": inst["v"],
                        "r": inst["r"],
                        "ground_truth_sat": inst["ground_truth_sat"],
                        "c_enum": inst["c_enum"],
                        "gt_enum_checked": inst["gt_enum_checked"],
                        "num_vars": inst["num_vars"],
                        "num_clauses": inst["num_clauses"],
                        "parity_ok": parity_ok,
                        **res,
                    }
                    f_out.write(json.dumps(row) + "\n")

                if inst.get("msolve_path"):
                    mres = run_msolve(msolve_path, inst["msolve_path"], cfg["msolve_timeout_sec"])
                    mrow = {
                        "id": inst["id"],
                        "m": inst["m"],
                        "p": inst["p"],
                        "v": inst["v"],
                        "r": inst["r"],
                        "ground_truth_sat": inst["ground_truth_sat"],
                        "c_enum": inst["c_enum"],
                        **mres,
                    }
                    f_ms.write(json.dumps(mrow) + "\n")

                if (idx + 1) % 180 == 0:
                    print(f"[mitm] progress {idx + 1}/{len(manifest)} (mismatches={mismatches})", flush=True)

        assert mismatches == 0, f"CRITICAL: {mismatches} SAT/UNSAT parity mismatches!"
        print(f"[mitm] complete: {len(manifest) * 2} solver runs, 0 parity mismatches", flush=True)

        # 4. A/A replicate control (2 cells per m, 10 instances each: p=4099, v in {8, 16}, r in 0..5 and 15..20)
        aa_results_path = DATA_DIR / "results_aa.jsonl"
        aa_selected = [
            inst for inst in manifest
            if inst["p"] == 4099 and inst["v"] in (8, 16) and (inst["r"] < 5 or 15 <= inst["r"] < 20)
        ]
        with aa_results_path.open("w") as f_aa:
            for inst in aa_selected:
                for solver_name, solver_path in [("cadical", cadical_path), ("kissat", kissat_path)]:
                    res = run_solver_on_cnf(solver_name, solver_path, inst["cnf_path"], cfg["solver_timeout_sec"])
                    f_aa.write(json.dumps({
                        "solver": solver_name,
                        "id": inst["id"],
                        "m": inst["m"],
                        "p": inst["p"],
                        "v": inst["v"],
                        "r": inst["r"],
                        "ground_truth_sat": inst["ground_truth_sat"],
                        **res,
                    }) + "\n")
        print(f"[aa] complete: {len(aa_selected) * 2} replicate runs", flush=True)

        # 5. Stratified pure bit-blasted EC-PDP CNF panel (no pair table!)
        bb_dir = tmp / "bitblast"
        subprocess.run(
            [
                str(RUST_BIN),
                "generate",
                "--out", str(bb_dir),
                "--encoding", "bitblast",
                "--seed", str(cfg["master_seed"] + 17),
                "--primes", "4099",
                "--arities", "2,3,4",
                "--fb-sizes", "6,8,12,16",
                "--sat-per-cell", "2",
                "--unsat-per-cell", "2",
                "--msolve-per-cell", "0",
            ],
            check=True,
            capture_output=True,
            text=True,
        )
        bb_manifest = [json.loads(line) for line in (bb_dir / "manifest.jsonl").read_text().splitlines() if line.strip()]
        bb_results_path = DATA_DIR / "results_bitblast.jsonl"
        bb_mismatches = 0
        with bb_results_path.open("w") as f_bb:
            for inst in bb_manifest:
                for solver_name, solver_path in [("cadical", cadical_path), ("kissat", kissat_path)]:
                    res = run_solver_on_cnf(solver_name, solver_path, inst["cnf_path"], cfg["solver_timeout_sec"])
                    parity_ok = (res["sat"] == inst["ground_truth_sat"]) if res["status"] == "solved" else None
                    if parity_ok is False:
                        bb_mismatches += 1
                    f_bb.write(json.dumps({
                        "encoding": "bitblast",
                        "solver": solver_name,
                        "id": inst["id"],
                        "m": inst["m"],
                        "p": inst["p"],
                        "v": inst["v"],
                        "r": inst["r"],
                        "ground_truth_sat": inst["ground_truth_sat"],
                        "c_enum": inst["c_enum"],
                        "num_vars": inst["num_vars"],
                        "num_clauses": inst["num_clauses"],
                        "parity_ok": parity_ok,
                        **res,
                    }) + "\n")
        assert bb_mismatches == 0, f"CRITICAL: {bb_mismatches} bitblast parity mismatches!"
        print(f"[bitblast] complete: {len(bb_manifest) * 2} solver runs, 0 parity mismatches", flush=True)


if __name__ == "__main__":
    main()
