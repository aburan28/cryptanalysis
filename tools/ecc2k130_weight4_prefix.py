"""Reaudit the exact weight-four prefix of the retained weight-five census."""

import hashlib
import json
from math import comb
from pathlib import Path
import resource
import sys
import time
from decimal import Decimal, getcontext

import ecc2k130_weight5_census as census


ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / ".resume/weight4-prefix/prefix.json"
MANIFEST = ROOT / "suite/docs/ic/runs/ecc2k130-weight5-census-20261225/batch-00-08.json"
PROFILE = ROOT / "suite/docs/ic/params/ecc2k130-fixed.json"
PREFIX = 1 + sum(comb(131, weight) // 131 for weight in range(1, 5))


def main():
    started = time.monotonic()
    before = resource.getrusage(resource.RUSAGE_SELF)
    if PREFIX != 92_302:
        raise AssertionError("unexpected weight-four orbit prefix")
    batch = json.loads(MANIFEST.read_text())
    verified = [census.validate_shard(number) for number in (0, 1)]
    for number, row in enumerate(verified):
        committed = batch["shards"][number]
        if any(row[key] != committed[key] for key in ("sha256", "records", "start", "next")):
            raise ValueError("retained shard does not match committed batch manifest")
    keys = set()
    rational = identity = projected = no_lift = 0
    prefix_hash = hashlib.sha256()
    records = 0
    prefix_record_bytes = 0
    for number in (0, 1):
        _, _, path = census.shard_spec(number)
        with path.open("rb") as source:
            for line in source:
                if line.startswith(b"#"):
                    continue
                if records == PREFIX:
                    following = line.rstrip(b"\n").split(b"\t")
                    if int(following[0]) != PREFIX or int(following[1], 16).bit_count() != 5:
                        raise ValueError("weight-four prefix is not followed by weight five")
                    break
                fields = line.rstrip(b"\n").split(b"\t")
                if len(fields) != 4 or int(fields[0]) != records:
                    raise ValueError(f"missing or out-of-order prefix record {records}")
                if int(fields[1], 16).bit_count() > 4:
                    raise ValueError("weight-five seed appeared inside weight-four prefix")
                prefix_hash.update(line)
                prefix_record_bytes += len(line)
                key = fields[3]
                if key == b"no_lift":
                    no_lift += 1
                    if fields[2] != b"0":
                        raise ValueError("nonrational input has a lift")
                elif key == b"identity":
                    identity += 1
                    rational += 1
                    if fields[2] != b"1":
                        raise ValueError("identity source has wrong lift count")
                else:
                    projected += 1
                    rational += 1
                    if fields[2] != b"2":
                        raise ValueError("projected source has wrong lift count")
                    keys.add(int(key, 16))
                records += 1
        if records == PREFIX:
            break
    if records != PREFIX or rational + no_lift != PREFIX or projected + identity != rational:
        raise ValueError("incomplete or inconsistent weight-four prefix")
    exceptions = sorted(keys.intersection((0, (1 << 131) - 1)))
    if exceptions:
        raise ValueError("projected factor base has short Frobenius orbit")
    subgroup_order = int(json.loads(PROFILE.read_text())["curve"]["subgroup_order"])
    points = len(keys) * 262
    getcontext().prec = 35
    average = Decimal(points**6) / Decimal(subgroup_order)
    after = resource.getrusage(resource.RUSAGE_SELF)
    report = {
        "schema": "ecc2k130.weight4_prefix/v1",
        "source_batch_manifest_sha256": hashlib.sha256(MANIFEST.read_bytes()).hexdigest(),
        "source_shards": verified,
        "source_full_shard_bytes_validated": sum(row["bytes"] for row in verified),
        "prefix_record_bytes": prefix_record_bytes,
        "prefix_records_sha256": prefix_hash.hexdigest(),
        "candidate_x_orbits": records,
        "rational_x_orbits": rational,
        "no_lift_input_orbits": no_lift,
        "projected_input_orbits": projected,
        "identity_input_orbits": identity,
        "signed_orbit_columns": len(keys),
        "short_orbit_keys": exceptions,
        "signed_points": points,
        "subgroup_order": str(subgroup_order),
        "average_ordered_six_sum_representations": str(average),
        "passes_predeclared_capacity_gate": average >= 100 and len(keys) <= 100_000 and not exceptions,
        "parse_wall_s": time.monotonic() - started,
        "parse_self_user_s": after.ru_utime - before.ru_utime,
        "parse_self_sys_s": after.ru_stime - before.ru_stime,
        "peak_self_rss_kb": after.ru_maxrss,
    }
    OUT.parent.mkdir(parents=True, exist_ok=True)
    with OUT.open("x") as sink:
        json.dump(report, sink, indent=2)
        sink.write("\n")
    print(json.dumps({"output": str(OUT), "sha256": hashlib.sha256(OUT.read_bytes()).hexdigest(),
                      "columns": len(keys), "points": points, "average": str(average),
                      "passes_gate": report["passes_predeclared_capacity_gate"]}, indent=2))


if __name__ == "__main__":
    if len(sys.argv) != 1:
        raise SystemExit("usage: ecc2k130_weight4_prefix.py")
    main()
