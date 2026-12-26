"""Losslessly reconstruct one run's native CSV from committed target-cluster shards."""
import gzip
import hashlib
import sys
from pathlib import Path

ROOT = Path(__file__).parent
EXPECTED = {
    "initial": "b62a6cf411b053528ba8a29053b0c752c2ad50189b8a94b2c6271c7b4180cc7b",
    "corrected": "2de89b7e805c6d6d7bb2e0b286c4c8aaf7e0a23b9f31aa8740aa51e2872b655b",
}
if len(sys.argv) != 3 or sys.argv[1] not in EXPECTED:
    raise SystemExit("usage: reconstruct_rows.py initial|corrected OUTPUT.csv")
kind, out = sys.argv[1], Path(sys.argv[2])
prefix = "initial_rows" if kind == "initial" else "corrected_rows"
chunks = [gzip.decompress((ROOT / f"{prefix}_c{ci}_b{block}.csv.gz").read_bytes())
          for ci in range(4) for block in range(4)]
headers = [chunk.partition(b"\n")[0] + b"\n" for chunk in chunks]
assert len(set(headers)) == 1
assert all(chunk.count(b"\n") == 1025 for chunk in chunks)
data = headers[0] + b"".join(chunk[len(headers[0]):] for chunk in chunks)
assert hashlib.sha256(data).hexdigest() == EXPECTED[kind]
out.write_bytes(data)
print(f"{kind}: {len(data)} bytes; sha256 {EXPECTED[kind]}; 16 shards, 16,384 rows")
