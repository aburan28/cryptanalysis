#!/usr/bin/env bash
# Amendment A2 (PROTOCOL.md): rerun L1 rr and rrsub, phase 1, at --jobs 1,
# sequentially, with the pinned instrument (pilot binary built at 0323b22c7)
# and the pinned runner (workspace tools/lead_sweep.py, blob 1ad9d794).
#
# Hardened 2026-12-03 after the owner's review of cryptanalysis #2254:
# - the runner check hashes the working-tree file that executes
#   (git hash-object), not HEAD's blob, and requires the runner tree clean;
# - registry, spec, pilot binary, instrument commit, interpreter version and
#   interpreter binary are checked against pinned values before every spec;
# - LEAD_SWEEP_* overrides must be unset; no other pilot or sweep may be
#   running (A2 needs an idle host);
# - a launch receipt (runs/launch-<spec>-<UTC>.json) records the full launch
#   identity before the sweep starts;
# - any failure (benchrec init or run, the sweep's exit status, a missing
#   verdict) stops the launcher: set -euo pipefail, no "continue anyway".
# Usage: run_phase1_jobs1.sh            (both specs)
#        SPECS=lead-rrsub-presentation run_phase1_jobs1.sh
#        CHECK_ONLY=1 run_phase1_jobs1.sh   (identity checks only)
set -euo pipefail

CA=/home/user/cryptanalysis
CA_INSTR=/home/user/ca-l1-0323b22c7
RUNNER=/home/user/ws-runner-1ad9d794
D=$CA/research/relation_leads_20261202/l1_rr_presentation
OUT=$D/runs
PY=/usr/local/bin/python3.13
PILOT=$CA_INSTR/suite/target/release/examples/pkm_tower_pilot

PIN_PILOT_SHA=755926f1943b8c8638c5221a380e61517ca13f4ba81c63f2e00a958cd1cbf378
PIN_RUNNER_BLOB=1ad9d7941666ce392ae162b83d709e3a24c1e7e5
PIN_REGISTRY_SHA=e840213ad5cfcc8c9d676204ee68ff3b9050f34bc91f73940a8327131d38bee2
PIN_INSTR_COMMIT=0323b22c71f5d93baf7fd0c3b61c232cf1159d1e
PIN_PY_VERSION=3.13.18
PIN_PY_SHA=3fff8e682225671f0ab9659e9a0f540f7c81491352004fc1397b16f57bed56ca
declare -A PIN_SPEC_SHA=(
  [lead-rr-presentation]=82add8637bd79c4c2bca052b877c22ee41d0d566241d65b3a7da329d27accb81
  [lead-rrsub-presentation]=7230977e30add96cc01e09539945836cd76511c48c195c691da1f76bf28b931d
)
declare -A LEAD_ID=(
  [lead-rr-presentation]=LEAD-pkm-rr-presentation-20261202
  [lead-rrsub-presentation]=LEAD-pkm-rrsub-presentation-20261202
)

ts() { date -u +%FT%TZ; }
fail() { echo "$(ts) ABORT: $*" >&2; exit 2; }
sha() { sha256sum "$1" | cut -d' ' -f1; }

check_identity() {
  local spec=$1
  [ -z "${LEAD_SWEEP_REGISTRY:-}${LEAD_SWEEP_CRYPTANALYSIS:-}${LEAD_SWEEP_OUT:-}" ] \
    || fail "LEAD_SWEEP_* override set in the environment"
  [ "$(sha "$PILOT")" = "$PIN_PILOT_SHA" ] || fail "pilot sha256 $(sha "$PILOT")"
  [ "$(git -C "$RUNNER" hash-object tools/lead_sweep.py)" = "$PIN_RUNNER_BLOB" ] \
    || fail "runner working file blob $(git -C "$RUNNER" hash-object tools/lead_sweep.py)"
  [ -z "$(git -C "$RUNNER" status --porcelain -- tools/lead_sweep.py docs/lead-testing)" ] \
    || fail "runner worktree not clean"
  [ "$(sha "$RUNNER/docs/lead-testing/registry.json")" = "$PIN_REGISTRY_SHA" ] || fail "registry sha256"
  [ "$(git -C "$CA_INSTR" rev-parse HEAD)" = "$PIN_INSTR_COMMIT" ] || fail "instrument commit"
  [ -z "$(git -C "$CA_INSTR" status --porcelain)" ] || fail "instrument worktree not clean"
  [ "$("$PY" -c 'import sys; print(sys.version.split()[0])')" = "$PIN_PY_VERSION" ] || fail "interpreter version"
  [ "$(sha "$(readlink -f "$PY")")" = "$PIN_PY_SHA" ] || fail "interpreter binary sha256"
  [ "$(sha "$D/$spec.json")" = "${PIN_SPEC_SHA[$spec]}" ] || fail "spec $spec sha256 $(sha "$D/$spec.json")"
  if pgrep -f 'pkm_tower_pilot|lead_sweep.py run' >/dev/null; then
    fail "another pilot or sweep is running: $(pgrep -af 'pkm_tower_pilot|lead_sweep.py run' | head -3)"
  fi
}

write_receipt() {
  local spec=$1 stamp=$2 rec=$3 receipt=$4
  "$PY" - "$spec" "$stamp" "$rec" "$receipt" <<'EOF'
import json, os, platform, subprocess, sys
spec, stamp, rec, receipt = sys.argv[1:]
sh = lambda *c: subprocess.run(c, capture_output=True, text=True, check=True).stdout.strip()
env = os.environ
CA, D, RUNNER, INSTR, PY = env["CA"], env["D"], env["RUNNER"], env["CA_INSTR"], env["PY"]
out = {
    "schema": "rel-leads-a2-launch/v1", "spec": spec, "launched_utc": stamp, "bench_record": rec,
    "command": [PY, "tools/lead_sweep.py", "run", f"{D}/{spec}.json", "--phase", "1", "--jobs", "1",
                "--cryptanalysis", INSTR, "--out-root", f"{D}/runs"],
    "cwd": RUNNER,
    "spec_sha256": sh("sha256sum", f"{D}/{spec}.json").split()[0],
    "runner": {"path": f"{RUNNER}/tools/lead_sweep.py", "head": sh("git", "-C", RUNNER, "rev-parse", "HEAD"),
               "working_blob": sh("git", "-C", RUNNER, "hash-object", "tools/lead_sweep.py"),
               "registry_sha256": sh("sha256sum", f"{RUNNER}/docs/lead-testing/registry.json").split()[0]},
    "instrument": {"path": INSTR, "commit": sh("git", "-C", INSTR, "rev-parse", "HEAD"),
                   "clean": sh("git", "-C", INSTR, "status", "--porcelain") == "",
                   "pilot_sha256": sh("sha256sum", env["PILOT"]).split()[0]},
    "interpreter": {"path": PY, "resolved": os.path.realpath(PY), "version": platform.python_version(),
                    "sha256": sh("sha256sum", os.path.realpath(PY)).split()[0]},
    "study_checkout": {"path": CA, "commit": sh("git", "-C", CA, "rev-parse", "HEAD"),
                       "benchrec_blob": sh("git", "-C", CA, "hash-object", "tools/benchrec.py")},
    "host": {"node": platform.node(), "machine": platform.machine(), "cpus": os.cpu_count(),
             "loadavg": open("/proc/loadavg").read().split()[:3],
             "mem_available_kib": int(next(l.split()[1] for l in open("/proc/meminfo") if l.startswith("MemAvailable"))),
             "top_cpu_processes": sh("ps", "-eo", "pid,pcpu,rss,etimes,comm", "--sort=-pcpu").splitlines()[:6]},
}
json.dump(out, open(receipt, "w"), indent=1)
open(receipt, "a").write("\n")
EOF
}

export CA D RUNNER CA_INSTR PY PILOT
if [ "${CHECK_ONLY:-0}" = 1 ]; then
  for spec in ${SPECS:-lead-rr-presentation lead-rrsub-presentation}; do
    [ -n "${PIN_SPEC_SHA[$spec]:-}" ] || fail "unknown spec $spec"
    check_identity "$spec"
    echo "$(ts) identity ok: $spec"
  done
  exit 0
fi
for spec in ${SPECS:-lead-rr-presentation lead-rrsub-presentation}; do
  [ -n "${PIN_SPEC_SHA[$spec]:-}" ] || fail "unknown spec $spec"
  check_identity "$spec"
  stamp=$(date -u +%Y%m%dT%H%M%SZ)
  init_out=$(cd "$CA" && "$PY" tools/benchrec.py init --slug "pkm-${spec#lead-}-phase1-jobs1" \
             --problem pkm-tower-presentation-max-cols) || fail "benchrec init failed"
  rec=${init_out%%$'\n'*}
  [ -n "$rec" ] && [ -f "$CA/$rec" ] || fail "benchrec init gave no record: $init_out"
  receipt=$OUT/launch-${spec#lead-}-$stamp.json
  write_receipt "$spec" "$stamp" "$rec" "$receipt" || fail "launch receipt not written"
  echo "$(ts) start $spec record=$rec receipt=$receipt"
  rc=0
  (cd "$RUNNER" && "$PY" "$CA/tools/benchrec.py" --root "$CA" run "$CA/$rec" -- \
      "$PY" tools/lead_sweep.py run "$D/$spec.json" --phase 1 --jobs 1 \
      --cryptanalysis "$CA_INSTR" --out-root "$OUT") || rc=$?
  echo "$(ts) done $spec exit=$rc"
  [ "$rc" -eq 0 ] || fail "sweep $spec exited $rc (0 means a PASS or FAIL verdict was written)"
  run_dir=$(ls -d "$OUT/${LEAD_ID[$spec]}"/*-phase1 | sort | tail -1)
  [ "$(basename "$run_dir")" \> "${stamp%Z}" ] || fail "no run directory newer than the launch ($run_dir)"
  [ -f "$run_dir/verdict.json" ] || fail "no verdict in $run_dir"
  echo "$(ts) verdict $spec $("$PY" -c 'import json,sys; print(json.load(open(sys.argv[1]))["verdict"])' "$run_dir/verdict.json") $run_dir"
done
