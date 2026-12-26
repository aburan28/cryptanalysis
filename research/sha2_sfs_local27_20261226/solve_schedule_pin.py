#!/usr/bin/env python3
"""Solve the schedule-pinned local CNF with CaDiCaL and check a witness."""

import argparse
import hashlib
import importlib.util
import json
from pathlib import Path
import resource
import time

import pysat
from pysat.formula import CNF
from pysat.solvers import Solver

ROOT = Path(__file__).resolve().parents[2]
CHECKER = ROOT / "research/sha256-38step-verification-20261130/sha256_reduced.py"
MEMORY_BYTES = 4 * 1024**3
CONFLICT_BUDGET = 5_000_000


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def word(lits, values):
    result = 0
    for i, lit in enumerate(lits):
        bit = values[abs(lit)]
        if lit < 0:
            bit = not bit
        result |= int(bit) << i
    return result


def hex_words(words):
    return "".join(f"{w:08x}" for w in words)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("cnf", type=Path)
    parser.add_argument("mapping", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    resource.setrlimit(resource.RLIMIT_AS, (MEMORY_BYTES, MEMORY_BYTES))
    spec = importlib.util.spec_from_file_location("sha256_reduced", CHECKER)
    sha = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(sha)
    sha.selftest()
    mapping = json.loads(args.mapping.read_text())
    cnf = CNF(from_file=str(args.cnf))
    assert cnf.nv == mapping["n_vars"] and len(cnf.clauses) == mapping["n_clauses"]
    started = time.monotonic()
    with Solver(name="cadical195", bootstrap_with=cnf.clauses) as solver:
        solver.conf_budget(CONFLICT_BUDGET)
        solved = solver.solve_limited()
        stats = solver.accum_stats()
        model = solver.get_model() if solved is True else None
    report = {
        "schema": "sha2-sfs-schedule-pin-result/v1",
        "solver": "pysat cadical195",
        "pysat_version": pysat.__version__,
        "conflict_budget": CONFLICT_BUDGET,
        "memory_cap_bytes": MEMORY_BYTES,
        "status": {True: "Sat", False: "Unsat", None: "Unknown"}[solved],
        "elapsed_seconds": time.monotonic() - started,
        "stats": stats,
        "cnf_sha256": digest(args.cnf),
        "map_sha256": digest(args.mapping),
        "standalone_checker_sha256": digest(CHECKER),
        "witness": None,
    }
    if model is not None:
        model_path = args.output.with_suffix(".model.json")
        model_path.write_text(json.dumps(model) + "\n")
        values = {abs(lit): lit > 0 for lit in model}
        h = [word(lits, values) for lits in mapping["h_lits"]]
        m1 = [word(lits, values) for lits in mapping["m1_lits"]]
        m2 = [word(lits, values) for lits in mapping["m2_lits"]]
        support = [i for i in range(16) if m1[i] != m2[i]]
        delta = mapping["d4"]
        checks = {
            "distinct": m1 != m2,
            "exact_support": support == [4, 12, 13],
            "fixed_w4": m1[4] == 0,
            "d4": (m2[4] - m1[4]) & 0xFFFFFFFF == delta,
            "d12": (m2[12] - m1[12]) & 0xFFFFFFFF == mapping["d12"],
            "d13": (m2[13] - m1[13]) & 0xFFFFFFFF == mapping["d13"],
            "collide_14": sha.F(h, m1, 14) == sha.F(h, m2, 14),
            "collide_27": sha.F(h, m1, 27) == sha.F(h, m2, 27),
            "not_collide_28": sha.F(h, m1, 28) != sha.F(h, m2, 28),
        }
        report["witness"] = {
            "h": hex_words(h),
            "m1": hex_words(m1),
            "m2": hex_words(m2),
            "support": support,
            "model_sha256": digest(model_path),
            "checks": checks,
            "standalone_pass": all(checks.values()),
        }
    args.output.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"status": report["status"], "stats": stats,
                      "standalone_pass": report["witness"] and report["witness"]["standalone_pass"]}))


if __name__ == "__main__":
    main()
