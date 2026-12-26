#!/usr/bin/env bash
# Paired A/B for the end-to-end plane-quartic Diem line-relation index calculus, frozen by PREREG.md (study pq-diem-20261208).
# Arms, per (P, seed); the instance (curve + planted target) is identical for every arm of a cell (same --field, --seed):
#   base   hec run --model plane-quartic --field P --seed S --order-from auto --force --fb-cap 500000   (Diem lines, full rational-point base)
#   comb   base + --restart-comb 8
#   lp     base + --large-primes 2
#   rhop   hec rho --model plane-quartic ... --rho-predict-only          (matched rho cost model, negation map; no walk)
#   rho    hec rho --model plane-quartic ...                             (matched rho, measured walk on the same planted target)
# Arm order inside a cell is the stable hash order of (study, master, P, seed, arm): reproducible, never dependent on outcomes.
# Every run is single threaded (RAYON_NUM_THREADS=1). This script runs the binary and keeps the raw JSON; it computes nothing about the
# result: summarising and the decision rules are in pq_summary.py.
# Pilot (harness check, no tunable):  PS="2003 20011 40009" SEEDS=1358957281 REPLAY_SEEDS= bash pq_ab.sh OUT/pilot
# Measured:  bash pq_ab.sh OUT/measured
# Restart safety: a finished cell (exit 0 recorded in runs.tsv) is skipped on a rerun; host.log gets one line per cell.
# [pcc:unverified] within-engine A/B on a shared cloud container.
set -u
cd "$(git rev-parse --show-toplevel)/suite" || exit 2
BIN=${BIN:-target/release/ca-ic}
OUT=${1:?usage: pq_ab.sh OUTDIR}
STUDY=${STUDY:-pq-diem-20261208}
MASTER=${MASTER:-0x84d43085c1157a6e}
PS=${PS:-"2003 8009 20011 40009 80021"}
# Measured panel: sha256("$STUDY/seed/v1|$MASTER|measured|i")[:4], i = 1..3 (4..6 are the PREREG replacements).
SEEDS=${SEEDS:-"3432585016 1601178811 2774610071"}
# Seeds whose cells are run a second time (replay and A/A noise control).
REPLAY_SEEDS=${REPLAY_SEEDS-"3432585016"}   # no colon: an explicitly empty value means no replay pass
ARMS=${ARMS:-"base comb lp rhop rho"}
FBCAP=${FBCAP:-500000}
CELL_TIMEOUT=${CELL_TIMEOUT:-1800}
export RAYON_NUM_THREADS=1
mkdir -p "$OUT"
TSV="$OUT/runs.tsv"
[ -s "$TSV" ] || printf 'pass\tP\tseed\tarm\texit\twall_s\tjson\n' > "$TSV"

arm_flags() { # the subcommand + flags for one arm, given P and seed
  local arm=$1 p=$2 s=$3
  local inst="--model plane-quartic --field $p --seed $s --order-from auto --force --fb-cap $FBCAP --max-seconds 3600"
  case "$arm" in
    base) echo "run $inst" ;;
    comb) echo "run $inst --restart-comb 8" ;;
    lp)   echo "run $inst --large-primes 2" ;;
    rhop) echo "rho $inst --rho-predict-only" ;;
    rho)  echo "rho $inst" ;;
    *) echo "unknown arm $arm" >&2; return 1 ;;
  esac
}

ordered_arms() { # stable hash order for one (P, seed) cell
  local p=$1 seed=$2 a
  for a in $ARMS; do
    printf '%s %s\n' "$(printf '%s' "$STUDY/order/v1|$MASTER|$p|$seed|$a" | sha256sum | cut -c1-16)" "$a"
  done | sort | cut -d' ' -f2
}

host_line() {
  printf '%s\t%s\t%s\t%s\n' "$(date -u +%FT%TZ)" "$(grep -m1 'model name' /proc/cpuinfo | cut -d: -f2- | sed 's/^ *//')" \
    "$(nproc)" "$(cut -d' ' -f1-3 /proc/loadavg)" >> "$OUT/host.log"
}

run_cell() { # pass P seed arm
  local pass=$1 p=$2 seed=$3 arm=$4
  local f="$OUT/pq_${p}_${seed}_${arm}_p${pass}.json"
  if awk -F'\t' -v p="$pass" -v n="$p" -v s="$seed" -v a="$arm" '$1==p && $2==n && $3==s && $4==a && $5==0 {f=1} END {exit !f}' "$TSV"; then
    return 0
  fi
  host_line
  local sub; sub=$(arm_flags "$arm" "$p" "$seed") || return 1
  local t0 t1 rc
  t0=$(date +%s.%N)
  timeout "$CELL_TIMEOUT" "$BIN" hec $sub --json 2>"$f.err" >"$f"
  rc=$?
  t1=$(date +%s.%N)
  printf '%s\t%s\t%s\t%s\t%s\t%.3f\t%s\n' "$pass" "$p" "$seed" "$arm" "$rc" \
    "$(echo "$t1 - $t0" | bc -l)" "$f" >> "$TSV"
}

for p in $PS; do
  for seed in $SEEDS; do
    for arm in $(ordered_arms "$p" "$seed"); do
      run_cell 1 "$p" "$seed" "$arm"
    done
  done
done
for p in $PS; do
  for seed in $REPLAY_SEEDS; do
    for arm in $(ordered_arms "$p" "$seed"); do
      run_cell 2 "$p" "$seed" "$arm"
    done
  done
done
echo "done: $TSV"
