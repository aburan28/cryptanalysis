#!/usr/bin/env bash
# Paired A/B for the explicit genus-3 group law (--explicit-add), frozen by PREREG.md (study hec-explicitadd-20261208).
# The baseline carries --fast-places (the programme's current best relation path); ea1 adds --explicit-add, so the A/B
# isolates the group-law change. Arms, per (nb, seed):
#   f14_ea<0|1>   hec run --relations decomposition --decomp-fold14 --decomp-fb-alpha 0.75 --large-primes 2 --restart-comb 8 --fast-places [--explicit-add]
#   f2_ea<0|1>    hec run --relations decomposition --decomp-fold   --decomp-fb-alpha 0.75 --large-primes 2 --restart-comb 8 --fast-places [--explicit-add]
#   walk_ea<0|1>  hec run --relations walk --restart-comb 8 --fast-places [--explicit-add]           (nb <= WALK_MAX_NB)
#   rhop       hec rho --rho-predict-only                                        (rho cost model, negation map)
#   rhopa      hec rho --rho-predict-only --rho-automorphism                     (the model with the order-7 x-scaling automorphism)
# The instance flags are identical for every arm of a (nb, seed) cell. Arm order inside a cell is the stable hash order of
# (study, master seed, nb, seed, arm): reproducible, never dependent on outcomes. Single threaded (RAYON_NUM_THREADS=1).
# This script runs the binary and keeps the raw JSON; summarising and the decision rules are in explicitadd_summary.py.
# Pilot (harness check, no tunable):   NBS="40 48 52" SEEDS=91964091 REPLAY_SEEDS= bash explicitadd_ab.sh OUT/pilot
# Measured:   bash explicitadd_ab.sh OUT/measured
# Restart safety: a finished cell (exit 0 recorded in runs.tsv) is skipped on a rerun; host.log gets one line per cell.
# [pcc:unverified] within-engine A/B on a shared cloud container.
set -u
cd "$(git rev-parse --show-toplevel)/suite" || exit 2
BIN=${BIN:-target/release/ca-ic}
OUT=${1:?usage: explicitadd_ab.sh OUTDIR}
STUDY=${STUDY:-hec-explicitadd-20261208}
MASTER=${MASTER:-0x50102f6b9eefe1ed}
NBS=${NBS:-"40 44 48 52"}
# Measured panel: sha256("$STUDY/seed/v1|$MASTER|measured|i")[:4], i = 1..3 (4..6 are the replacements of PREREG).
SEEDS=${SEEDS:-"1643126333 1602744998 1116207130"}
# Seeds whose cells are run a second time (replay and A/A noise control).
REPLAY_SEEDS=${REPLAY_SEEDS-"1643126333"}   # no colon: an explicitly empty value means no replay pass
COMB=${COMB:-8}   # the merged comb's window, the same in every arm
ARMS=${ARMS:-"f14_ea0 f14_ea1 f2_ea0 f2_ea1 walk_ea0 walk_ea1 rhop rhopa"}
WALK_MAX_NB=${WALK_MAX_NB:-44}
CELL_TIMEOUT=${CELL_TIMEOUT:-1800}
export RAYON_NUM_THREADS=1
mkdir -p "$OUT"
TSV="$OUT/runs.tsv"
[ -s "$TSV" ] || printf 'pass\tnb\tseed\tarm\texit\twall_s\tjson\n' > "$TSV"

arm_flags() {
  local ea=""
  [ "${1##*_ea}" = 1 ] && ea="--explicit-add"
  case "$1" in
    f14_ea*)  echo "hec run --relations decomposition --decomp-fold14 --decomp-fb-alpha 0.75 --large-primes 2 --restart-comb $COMB --fast-places $ea" ;;
    f2_ea*)   echo "hec run --relations decomposition --decomp-fold --decomp-fb-alpha 0.75 --large-primes 2 --restart-comb $COMB --fast-places $ea" ;;
    walk_ea*) echo "hec run --relations walk --restart-comb $COMB --fast-places $ea" ;;
    rhop)    echo "hec rho --rho-predict-only" ;;
    rhopa)   echo "hec rho --rho-predict-only --rho-automorphism" ;;
    *) echo "unknown arm $1" >&2; return 1 ;;
  esac
}

cell_arms() { # arms of one nb, with the walk budget rule applied
  local nb=$1 a
  for a in $ARMS; do echo "$a"; done | while read -r a; do
    case "$a" in walk_ea*) [ "$nb" -gt "$WALK_MAX_NB" ] && continue ;; esac
    echo "$a"
  done
}

ordered_arms() { # stable hash order for one (nb, seed) cell
  local nb=$1 seed=$2 a
  cell_arms "$nb" | while read -r a; do
    printf '%s %s\n' "$(printf '%s' "$STUDY/order/v1|$MASTER|$nb|$seed|$a" | sha256sum | cut -c1-16)" "$a"
  done | sort | cut -d' ' -f2
}

host_line() { # one line per cell in host.log
  printf '%s\t%s\t%s\t%s\n' "$(date -u +%FT%TZ)" "$(grep -m1 'model name' /proc/cpuinfo | cut -d: -f2- | sed 's/^ *//')" \
    "$(nproc)" "$(cut -d' ' -f1-3 /proc/loadavg)" >> "$OUT/host.log"
}

run_cell() { # pass nb seed arm
  local pass=$1 nb=$2 seed=$3 arm=$4
  local f="$OUT/hec_${nb}_${seed}_${arm}_p${pass}.json"
  if awk -F'\t' -v p="$pass" -v n="$nb" -v s="$seed" -v a="$arm" '$1==p && $2==n && $3==s && $4==a && $5==0 {f=1} END {exit !f}' "$TSV"; then
    return 0
  fi
  host_line
  local sub; sub=$(arm_flags "$arm") || return 1
  local t0 t1 rc
  t0=$(date +%s.%N)
  timeout "$CELL_TIMEOUT" "$BIN" $sub --model hyperelliptic --genus 3 --source jacobi \
    --n-bits "${nb},56" --seed "$seed" --no-fold --fb-cap 400000 --force \
    --max-seconds 3600 --json 2>"$f.err" >"$f"
  rc=$?
  t1=$(date +%s.%N)
  printf '%s\t%s\t%s\t%s\t%s\t%.3f\t%s\n' "$pass" "$nb" "$seed" "$arm" "$rc" \
    "$(echo "$t1 - $t0" | bc -l)" "$f" >> "$TSV"
}

for nb in $NBS; do
  for seed in $SEEDS; do
    for arm in $(ordered_arms "$nb" "$seed"); do
      run_cell 1 "$nb" "$seed" "$arm"
    done
  done
done
for nb in $NBS; do
  for seed in $REPLAY_SEEDS; do
    for arm in $(ordered_arms "$nb" "$seed"); do
      run_cell 2 "$nb" "$seed" "$arm"
    done
  done
done
echo "done: $TSV"
