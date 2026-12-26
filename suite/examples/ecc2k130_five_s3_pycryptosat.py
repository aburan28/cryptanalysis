"""Exploratory one-thread XOR-aware solve of the exported public-Q circuit.

Any SAT model is provisional until the native exact-group verifier replays it.
This script supplies no challenge-scalar or relation-yield claim.
"""

import argparse
import hashlib
import resource
import time

import pycryptosat


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("xcnf")
    parser.add_argument("--solve-seconds", type=int, default=30)
    parser.add_argument("--model-out")
    args = parser.parse_args()
    started = time.monotonic()
    solver = pycryptosat.Solver(threads=1)
    digest = hashlib.sha256()
    cnf_count = 0
    xor_count = 0
    header = None
    with open(args.xcnf, "rb") as source:
        for raw in source:
            digest.update(raw)
            line = raw.strip()
            if not line or line.startswith(b"c"):
                continue
            if line.startswith(b"p "):
                parts = line.split()
                if len(parts) != 4 or parts[1] != b"cnf":
                    raise ValueError("invalid DIMACS header")
                header = (int(parts[2]), int(parts[3]))
                continue
            if header is None:
                raise ValueError("missing DIMACS header")
            if line.startswith(b"x "):
                values = [int(v) for v in line[2:].split()]
                if not values or values[-1] != 0 or len(values) < 2:
                    raise ValueError("invalid XOR row")
                rhs = values[0] > 0
                solver.add_xor_clause([abs(v) for v in values[:-1]], rhs)
                xor_count += 1
            else:
                values = [int(v) for v in line.split()]
                if not values or values[-1] != 0:
                    raise ValueError("invalid CNF clause")
                solver.add_clause(values[:-1])
                cnf_count += 1
    if header is None or cnf_count + xor_count != header[1]:
        raise ValueError("DIMACS constraint count mismatch")
    setup_seconds = time.monotonic() - started
    print(
        f"engine=pycryptosat/{pycryptosat.__version__} "
        f"vars={header[0]} clauses={cnf_count} xors={xor_count} "
        f"sha256={digest.hexdigest()} setup_s={setup_seconds:.3f} "
        f"peak_rss_kb={resource.getrusage(resource.RUSAGE_SELF).ru_maxrss}",
        flush=True,
    )
    solved_at = time.monotonic()
    sat, model = solver.solve(time_limit=args.solve_seconds)
    solve_seconds = time.monotonic() - solved_at
    status = "sat_provisional" if sat is True else "unsat_unverified" if sat is False else "unknown"
    if sat is True and args.model_out:
        with open(args.model_out, "x", encoding="ascii") as sink:
            sink.write(" ".join(str(i) for i, bit in enumerate(model) if i and bit))
            sink.write("\n")
    print(
        f"status={status} solve_s={solve_seconds:.3f} "
        f"total_s={time.monotonic() - started:.3f} "
        f"peak_rss_kb={resource.getrusage(resource.RUSAGE_SELF).ru_maxrss}",
        flush=True,
    )


if __name__ == "__main__":
    main()
