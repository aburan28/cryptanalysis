#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
g++ -std=c++17 -O2 -Wall -Wextra -Werror p192_bielliptic_line_sweep.cpp \
  -lgmpxx -lgmp -lcrypto -o "$tmp/p192-bielliptic-line-sweep"
"$tmp/p192-bielliptic-line-sweep" 10000 10000 > "$tmp/actual.json"
python3 - "$tmp/actual.json" <<'PY'
import hashlib
import json
import pathlib
import sys

root = pathlib.Path(".")
record = json.loads((root / "RESULTS.json").read_text())
actual = json.loads(pathlib.Path(sys.argv[1]).read_text())
source_hash = hashlib.sha256((root / "p192_bielliptic_line_sweep.cpp").read_bytes()).hexdigest()
if source_hash != record["source_sha256"]:
    raise SystemExit("source hash differs from recorded run")
for key, expected in record["result"].items():
    if key in {"elapsed_seconds", "max_rss_kib"}:
        continue
    if actual[key] != expected:
        raise SystemExit(f"{key}: expected {expected}, got {actual[key]}")
if actual["rank"] != actual["unique_projected_rows"] or actual["dependencies"] != 0:
    raise SystemExit("deduplicated relation matrix did not replay")
if actual["fixed_base_rank_gate"] or actual["fixed_base_closed_rows"] != 0:
    raise SystemExit("fixed-base closure result did not replay")
if (actual["residual_kernel_dimension"] != 0
        or actual["recombined_closed_rows"] != 0
        or actual["recombined_rank_gate"]):
    raise SystemExit("large-prime recombination result did not replay")
print(json.dumps(actual, sort_keys=True))
PY
