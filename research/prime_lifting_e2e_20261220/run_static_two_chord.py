#!/usr/bin/env python3
import hashlib
import json
import re
import shutil
import subprocess
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
STATIC = REPO / "crates/prime-field-m3-cdclt/target/release/m3-static-cnf"
REPLAY = REPO / "crates/prime-field-m3-cdclt/target/release/m3-cnf-replay"
COMPACT = REPO / "crates/prime-field-m3-cdclt/tools/m3_compact_cnf.py"


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def run(command, log, allowed=(0,)):
    with Path(log).open("x") as stream:
        result = subprocess.run(command, cwd=REPO, stdout=stream, stderr=subprocess.STDOUT)
    if result.returncode not in allowed:
        raise RuntimeError(f"command failed ({result.returncode}): {command}; see {log}")
    return result.returncode


def operation_counters(log):
    counters = {}
    pattern = re.compile(r"^c\s+(decisions|conflicts|propagations|restarts)\s*:\s*([0-9]+)")
    for line in Path(log).read_text(errors="replace").splitlines():
        match = pattern.match(line)
        if match:
            counters[match.group(1)] = int(match.group(2))
    missing = {"decisions", "conflicts", "propagations", "restarts"} - counters.keys()
    if missing:
        raise RuntimeError(f"missing solver counters {sorted(missing)} in {log}")
    return counters


def cnf_header(path):
    for line in Path(path).read_text().splitlines():
        if line.startswith("p cnf "):
            _, _, variables, clauses = line.split()
            return int(variables), int(clauses)
    raise RuntimeError(f"missing CNF header: {path}")


def append_blocking(source, clause, destination):
    lines = Path(source).read_text().splitlines()
    output = []
    replaced = False
    for line in lines:
        if line.startswith("p cnf "):
            prefix, variables, clauses = line.rsplit(" ", 2)
            output.append(f"{prefix} {variables} {int(clauses) + 1}")
            replaced = True
        else:
            output.append(line)
    if not replaced:
        raise RuntimeError("cannot update CNF header")
    output.append(" ".join(str(lit) for lit in clause) + " 0")
    with Path(destination).open("x") as stream:
        stream.write("\n".join(output) + "\n")


def proof_check(cnf, proof, log):
    run(["drat-trim", str(cnf), str(proof), "-t", "300"], log)
    if "VERIFIED" not in Path(log).read_text(errors="replace"):
        raise RuntimeError(f"DRAT verification did not report VERIFIED: {log}")


def artifact(path):
    path = Path(path)
    return {"name": path.name, "sha256": sha256(path), "bytes": path.stat().st_size}


def solve_cnf(spec, case, arm, label, cnf, expected_sat, out, allow_unique):
    solver = spec["solver"]
    solution = out / f"{label}.solution"
    proof = out / f"{label}.drat"
    log = out / f"{label}.solver.log"
    command = [shutil.which("cadical"), *solver["arguments"], "-w", str(solution), str(cnf), str(proof)]
    code = run(command, log, allowed=(10, 20))
    expected_code = 10 if expected_sat else 20
    if code != expected_code:
        raise RuntimeError(f"unexpected solver result {code} for {label}; expected {expected_code}")
    row = {
        "label": label,
        "case": case["name"],
        "arm": arm,
        "result": "SAT" if code == 10 else "UNSAT",
        "result_code": code,
        "cnf": artifact(cnf),
        "solution": artifact(solution),
        "proof": artifact(proof),
        "solver_log": artifact(log),
        "counters": operation_counters(log),
    }
    if code == 10:
        if not allow_unique:
            raise RuntimeError("uniqueness continuation unexpectedly SAT")
        replay = out / f"{label}.replay.json"
        replay_log = out / f"{label}.replay.log"
        run([str(REPLAY), case["ir"], str(cnf), str(solution), str(replay)], replay_log)
        replay_data = json.loads(replay.read_text())
        if replay_data.get("group_replay") is not True:
            raise RuntimeError(f"native group replay failed for {label}")
        row["replay"] = artifact(replay)
        row["replay_log"] = artifact(replay_log)
        row["selector_assignment"] = replay_data["selector_assignment"]
        unique_cnf = out / f"{label}.blocked.cnf"
        append_blocking(cnf, replay_data["blocking_clause"], unique_cnf)
        unique = solve_cnf(spec, case, arm, f"{label}.unique", unique_cnf, False, out, False)
        return row, unique
    proof_check(cnf, proof, out / f"{label}.drat-check.log")
    row["drat_check_log"] = artifact(out / f"{label}.drat-check.log")
    return row, None


def main():
    if len(sys.argv) != 3:
        raise SystemExit("usage: run_static_two_chord.py INPUT.json NEW_OUTPUT_DIRECTORY")
    spec_path = Path(sys.argv[1]).resolve()
    spec = json.loads(spec_path.read_text())
    if shutil.which("cadical") is None or shutil.which("drat-trim") is None:
        raise RuntimeError("CaDiCaL or drat-trim unavailable")
    version = subprocess.check_output(["cadical", "--version"], text=True).strip()
    if version != spec["solver"]["version"]:
        raise RuntimeError(f"CaDiCaL version {version} does not match frozen input")
    out = Path(sys.argv[2]).resolve()
    out.mkdir(parents=True, exist_ok=False)
    primary = []
    continuations = []
    for case in spec["cases"]:
        ir = REPO / case["ir"]
        case = dict(case)
        case["ir"] = str(ir)
        if sha256(ir) != case["ir_sha256"]:
            raise RuntimeError(f"IR digest mismatch: {ir}")
        cnfs = {}
        for arm in spec["arms"]:
            cnf = out / f"{case['name']}.{arm}.cnf"
            emit_log = out / f"{case['name']}.{arm}.emit.log"
            if arm == "full-theory":
                run([str(STATIC), str(ir), str(cnf)], emit_log)
            elif arm == "two-chord":
                run(["python3", str(COMPACT), str(ir), str(cnf)], emit_log)
            else:
                raise RuntimeError(f"unknown arm {arm}")
            cnfs[arm] = cnf
        for arm, cnf in cnfs.items():
            label = f"{case['name']}.{arm}"
            row, unique = solve_cnf(
                spec, case, arm, label, cnf, case["expected_models"] > 0, out, True
            )
            variables, clauses = cnf_header(cnf)
            row["cnf_variables"] = variables
            row["cnf_clauses"] = clauses
            primary.append(row)
            if unique is not None:
                continuations.append(unique)
    lookup = {(row["case"], row["arm"]): row for row in primary}
    practical_signal = True
    for case in spec["cases"]:
        name = case["name"]
        baseline = lookup[(name, "full-theory")]["counters"]
        candidate = lookup[(name, "two-chord")]["counters"]
        if (candidate["decisions"] + candidate["conflicts"] >= baseline["decisions"] + baseline["conflicts"]
                or candidate["propagations"] > baseline["propagations"]):
            practical_signal = False
    summary = {
        "schema": "prime-m3-static-two-chord-result/v1",
        "input": str(spec_path),
        "input_sha256": sha256(spec_path),
        "solver_version": version,
        "all_correct": True,
        "practical_signal": practical_signal,
        "primary_rows": primary,
        "uniqueness_rows": continuations,
        "wall_time_comparison": False,
    }
    with (out / "summary.json").open("x") as stream:
        json.dump(summary, stream, indent=2, sort_keys=True)
        stream.write("\n")
    print(json.dumps({"all_correct": True, "practical_signal": practical_signal,
                      "primary_rows": len(primary), "uniqueness_rows": len(continuations)}))


if __name__ == "__main__":
    main()
