"""Resume and verify exact ECC2K-130 projected weight-five census shards.

The mathematical work is done by the native Rust example. This script runs
bounded cursor shards, validates every complete artifact, and counts distinct
projected Frobenius keys across them. It does not find point-sum relations.
"""

import argparse
import hashlib
import json
import math
import os
from pathlib import Path
import resource
import subprocess
import time


TOTAL = 2_364_078
SHARD_SIZE = 65_536
SHARDS = math.ceil(TOTAL / SHARD_SIZE)
ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / ".resume" / "weight5-census"
RUST = ROOT / "suite/target/release/examples/ecc2k130_weight5_census_shard"


def shard_spec(number):
    if not 0 <= number < SHARDS:
        raise ValueError("shard index outside the complete census")
    start = number * SHARD_SIZE
    limit = min(SHARD_SIZE, TOTAL - start)
    return start, limit, OUT / f"shard-{number:02d}-{start:07d}-{limit:05d}.tsv"


def validate_shard(number, keys=None):
    start, limit, path = shard_spec(number)
    digest = hashlib.sha256()
    rational = projected = identity = 0
    count = 0
    size = 0
    with path.open("rb") as source:
        header = source.readline()
        expected = f"# ecc2k130 projected normal weight<=5 start={start} limit={limit}\n".encode()
        if header != expected:
            raise ValueError(f"incorrect shard header: {path}")
        digest.update(header)
        size += len(header)
        column = source.readline()
        if column != b"# index\tseed_hex\tlifts\tprojected_orbit_key_or_status\n":
            raise ValueError(f"incorrect shard columns: {path}")
        digest.update(column)
        size += len(column)
        for expected_index in range(start, start + limit):
            line = source.readline()
            digest.update(line)
            size += len(line)
            fields = line.rstrip(b"\n").split(b"\t")
            if len(fields) != 4 or fields[0] != str(expected_index).encode():
                raise ValueError(f"missing or out-of-order record {expected_index}: {path}")
            lifts = int(fields[2])
            key = fields[3]
            rational += lifts > 0
            if key == b"identity":
                identity += 1
            elif key == b"no_lift":
                if lifts != 0:
                    raise ValueError(f"inconsistent nonlift: {path}")
            else:
                if lifts != 2:
                    raise ValueError(f"inconsistent projected lift: {path}")
                projected += 1
                if keys is not None:
                    keys.add(key)
            count += 1
        footer = source.readline()
        expected = f"# END next={start + limit} records={limit}\n".encode()
        if footer != expected or source.read(1):
            raise ValueError(f"missing or incorrect completed-shard footer: {path}")
        digest.update(footer)
        size += len(footer)
    if size != path.stat().st_size:
        raise ValueError(f"shard size changed while validating: {path}")
    return {
        "number": number,
        "start": start,
        "next": start + limit,
        "records": count,
        "rational": rational,
        "projected": projected,
        "identity": identity,
        "bytes": size,
        "sha256": digest.hexdigest(),
        "file": path.name,
    }


def run_batch(first, count):
    if count < 1 or first < 0 or first + count > SHARDS:
        raise ValueError("batch is outside the 37-shard census")
    OUT.mkdir(parents=True, exist_ok=True)
    manifest = OUT / f"batch-{first:02d}-{first + count:02d}.json"
    if manifest.exists():
        raise FileExistsError(manifest)
    started = time.monotonic()
    before = resource.getrusage(resource.RUSAGE_CHILDREN)
    records = []
    for number in range(first, first + count):
        start, limit, path = shard_spec(number)
        reused = path.exists()
        if not reused:
            command = ["timeout", "120s", str(RUST), str(start), str(limit), str(path)]
            completed = subprocess.run(command, capture_output=True, text=True, check=False)
            if completed.returncode != 0:
                raise RuntimeError(
                    f"shard {number} exited {completed.returncode}; inspect partial {path}: "
                    + completed.stderr[-1000:]
                )
        result = validate_shard(number)
        result["reused"] = reused
        records.append(result)
        print(
            f"shard={number} next={result['next']} projected={result['projected']} "
            f"bytes={result['bytes']} reused={reused}",
            flush=True,
        )
    after = resource.getrusage(resource.RUSAGE_CHILDREN)
    report = {
        "first": first,
        "count": count,
        "reused_shards": sum(row["reused"] for row in records),
        "wall_s": time.monotonic() - started,
        "user_s": after.ru_utime - before.ru_utime,
        "sys_s": after.ru_stime - before.ru_stime,
        "peak_child_rss_kb": after.ru_maxrss,
        "shards": records,
    }
    temporary = manifest.with_suffix(".json.tmp")
    with temporary.open("x", encoding="utf-8") as sink:
        json.dump(report, sink, indent=2)
        sink.write("\n")
        sink.flush()
        os.fsync(sink.fileno())
    temporary.rename(manifest)
    print(f"batch_manifest={manifest} wall_s={report['wall_s']:.3f}", flush=True)


def merge():
    started = time.monotonic()
    keys = set()
    rows = []
    for number in range(SHARDS):
        rows.append(validate_shard(number, keys))
    by_number = {}
    batch_reports = []
    for manifest in sorted(OUT.glob("batch-*.json")):
        with manifest.open(encoding="utf-8") as source:
            report = json.load(source)
        batch_reports.append(report)
        for row in report["shards"]:
            number = row["number"]
            if number in by_number:
                raise ValueError(f"duplicate batch coverage for shard {number}")
            by_number[number] = row
    for row in rows:
        prior = by_number.get(row["number"])
        if prior is None or any(prior[key] != row[key] for key in ("sha256", "records", "next")):
            raise ValueError(f"missing or mismatched batch manifest for shard {row['number']}")
    if sum(row["records"] for row in rows) != TOTAL:
        raise ValueError("incomplete candidate-orbit census")
    digest = hashlib.sha256()
    for row in rows:
        digest.update(f"{row['number']}:{row['sha256']}\n".encode())
    summary = {
        "candidate_x_orbits": TOTAL,
        "rational_x_orbits": sum(row["rational"] for row in rows),
        "projected_input_orbits": sum(row["projected"] for row in rows),
        "identity_input_orbits": sum(row["identity"] for row in rows),
        "signed_orbit_columns": len(keys),
        "signed_points_if_full_length": len(keys) * 262,
        "shard_bytes": sum(row["bytes"] for row in rows),
        "shard_digest_sha256": digest.hexdigest(),
        "batch_wall_s": sum(batch["wall_s"] for batch in batch_reports),
        "batch_user_s": sum(batch["user_s"] for batch in batch_reports),
        "batch_sys_s": sum(batch["sys_s"] for batch in batch_reports),
        "batch_peak_child_rss_kb": max(batch["peak_child_rss_kb"] for batch in batch_reports),
        "reused_shards": sum(batch["reused_shards"] for batch in batch_reports),
        "merge_wall_s": time.monotonic() - started,
        "merge_peak_rss_kb": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
    }
    path = OUT / "summary.json"
    with path.open("x", encoding="utf-8") as sink:
        json.dump(summary, sink, indent=2)
        sink.write("\n")
    print(json.dumps(summary, indent=2), flush=True)


def audit_full_length():
    """Exclude subfield abscissae, the only shorter Frobenius orbits at 131."""
    summary_path = OUT / "summary.json"
    summary_bytes = summary_path.read_bytes()
    summary = json.loads(summary_bytes)
    projected = 0
    exceptional = 0
    for number in range(SHARDS):
        _, _, path = shard_spec(number)
        with path.open(encoding="ascii") as source:
            for line in source:
                if line.startswith("#"):
                    continue
                key = line.rstrip().split("\t")[-1]
                if key in ("no_lift", "identity"):
                    continue
                projected += 1
                # In the declared type-II normal basis F2 = {0, 1}, with
                # coordinates 0 and 131 one-bits. Every other abscissa has
                # full Frobenius orbit because 131 is prime.
                exceptional += int(key, 16) in (0, (1 << 131) - 1)
    if projected != summary["projected_input_orbits"] or exceptional:
        raise ValueError("projected-key audit disagrees or found a short orbit")
    report = {
        "summary_sha256": hashlib.sha256(summary_bytes).hexdigest(),
        "checked_projected_records": projected,
        "subfield_keys": exceptional,
        "full_frobenius_orbit_length": 131,
        "rational_signs_per_abscissa": 2,
        "signed_orbit_columns": summary["signed_orbit_columns"],
        "signed_points": summary["signed_orbit_columns"] * 262,
    }
    path = OUT / "orbit-audit.json"
    with path.open("x", encoding="utf-8") as sink:
        json.dump(report, sink, indent=2)
        sink.write("\n")
    print(json.dumps(report, indent=2), flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    sub = parser.add_subparsers(dest="command", required=True)
    batch = sub.add_parser("batch")
    batch.add_argument("first", type=int)
    batch.add_argument("count", type=int)
    sub.add_parser("merge")
    sub.add_parser("audit")
    arguments = parser.parse_args()
    if arguments.command == "batch":
        run_batch(arguments.first, arguments.count)
    elif arguments.command == "merge":
        merge()
    else:
        audit_full_length()
