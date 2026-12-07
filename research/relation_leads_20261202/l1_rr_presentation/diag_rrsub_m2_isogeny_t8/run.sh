#!/usr/bin/env bash
# Post-hoc diagnostic (not a gate input; disclosed in README section 2).
# The rrsub phase-1 m = 2 cell was OOM-killed at the 5.83 GiB per-job ceiling
# before any isogeny t = 8 row finished. Rerun exactly those rows (same
# seed, same per-cell seed derivation kind/m/t/g, same planted/random
# counts) for raw and rrsub, one job at a time with an 11 GiB ceiling. The
# raw arm is a replay check against the phase-1 raw rows.
set -euo pipefail
HERE="$(cd "$(dirname "$0")" && pwd)"
PILOT=/home/user/cryptanalysis/suite/target/release/examples/pkm_tower_pilot
COMMON=(--p 786433 --m 2 --kinds isogeny --t-min 8 --max-t 8 --budget 60 --seed 1347112276
        --planted 3 --random 3 --ladder-t none --controls tower)
for pres in raw rrsub; do
  rm -f "$HERE/$pres.jsonl"
  python3 "$HERE/watch.py" --ceiling-gib 11 --wall 1800 --status "$HERE/$pres.status.json" -- \
    "$PILOT" "${COMMON[@]}" --tower-presentation "$pres" --out "$HERE/$pres.jsonl" || true
done
