#!/usr/bin/env bash
# Paired A/B for the superelliptic-quartic automorphism fold vs the unfolded line index calculus, frozen by PREREG.md (study pq-fold-20261209).
# Arms, per (model, P, seed); the instance (curve + planted target) is identical for every arm of a cell (same --model --field --seed):
#   nofold hec run --model MODEL --field P --seed S --order-from auto --force --fb-cap 500000 --no-fold   (baseline: automorphism NOT folded)
#   fold   hec run --model MODEL --field P --seed S --order-from auto --force --fb-cap 500000             (treatment: fold is the engine default)
#   rhop   hec rho --model MODEL ... --rho-predict-only          (matched rho cost model, negation map; no walk)
#   rho    hec rho --model MODEL ...                             (matched rho, measured walk on the same planted target)
# Arm order inside a cell is the stable hash order of (study, master, model, P, seed, arm): reproducible, never dependent on outcomes.
# Single threaded (RAYON_NUM_THREADS=1). This runs the binary and keeps the raw JSON; summarising and the decision rules are in fold_summary.py.
# LADDER is a space list of model:P tokens. Pilot (harness check, no tunable):
#   LADDER="picard:2011 quartic-y4:1009" SEEDS=3530196161 REPLAY_SEEDS= bash fold_ab.sh OUT/pilot
# Measured:  bash fold_ab.sh OUT/measured
# Restart safety: a finished cell (exit 0 recorded in runs.tsv) is skipped on a rerun; host.log gets one line per cell (with loadavg for contention).
# [pcc:unverified] within-engine A/B on a shared cloud container (7 sibling lever sessions may share the host CPU).
set -u
cd "$(git rev-parse --show-toplevel)/suite" || exit 2
BIN=${BIN:-target/release/ca-ic}
OUT=${1:?usage: fold_ab.sh OUTDIR}
STUDY=${STUDY:-pq-fold-20261209}
MASTER=${MASTER:-0xad32900a3440df82}
# Frozen ladders: picard (m=3, p=1 mod 3) five sizes; quartic-y4 (m=4, p=1 mod 4) single point.
LADDER=${LADDER:-"picard:1009 picard:2011 picard:4021 picard:6007 picard:8011 quartic-y4:1009"}
SEEDS=${SEEDS:-"269372172 3450205160 3905605652"}
REPLAY_SEEDS=${REPLAY_SEEDS-"269372172"}   # no colon: an explicitly empty value means no replay pass
ARMS=${ARMS:-"nofold fold rhop rho"}
FBCAP=${FBCAP:-500000}
CELL_TIMEOUT=${CELL_TIMEOUT:-1800}
export RAYON_NUM_THREADS=1
mkdir -p "$OUT"
TSV="$OUT/runs.tsv"
[ -s "$TSV" ] || printf 'pass\tmodel\tP\tseed\tarm\texit\twall_s\tjson\n' > "$TSV"

arm_flags() { # the subcommand + flags for one arm, given model, P and seed
  local arm=$1 model=$2 p=$3 s=$4
  local inst="--model $model --field $p --seed $s --order-from auto --force --fb-cap $FBCAP --max-seconds 3600"
  case "$arm" in
    nofold) echo "run $inst --no-fold" ;;
    fold)   echo "run $inst" ;;
    rhop)   echo "rho $inst --rho-predict-only" ;;
    rho)    echo "rho $inst" ;;
    *) echo "unknown arm $arm" >&2; return 1 ;;
  esac
}

ordered_arms() { # stable hash order for one (model, P, seed) cell
  local model=$1 p=$2 seed=$3 a
  for a in $ARMS; do
    printf '%s %s\n' "$(printf '%s' "$STUDY/order/v1|$MASTER|$model|$p|$seed|$a" | sha256sum | cut -c1-16)" "$a"
  done | sort | cut -d' ' -f2
}

host_line() {
  printf '%s\t%s\t%s\t%s\n' "$(date -u +%FT%TZ)" "$(grep -m1 'model name' /proc/cpuinfo | cut -d: -f2- | sed 's/^ *//')" \
    "$(nproc)" "$(cut -d' ' -f1-3 /proc/loadavg)" >> "$OUT/host.log"
}

run_cell() { # pass model P seed arm
  local pass=$1 model=$2 p=$3 seed=$4 arm=$5
  local f="$OUT/fold_${model}_${p}_${seed}_${arm}_p${pass}.json"
  if awk -F'\t' -v p="$pass" -v m="$model" -v n="$p" -v s="$seed" -v a="$arm" \
      '$1==p && $2==m && $3==n && $4==s && $5==a && $6==0 {f=1} END {exit !f}' "$TSV"; then
    return 0
  fi
  host_line
  local sub; sub=$(arm_flags "$arm" "$model" "$p" "$seed") || return 1
  local t0 t1 rc
  t0=$(date +%s.%N)
  timeout "$CELL_TIMEOUT" "$BIN" hec $sub --json 2>"$f.err" >"$f"
  rc=$?
  t1=$(date +%s.%N)
  printf '%s\t%s\t%s\t%s\t%s\t%s\t%.3f\t%s\n' "$pass" "$model" "$p" "$seed" "$arm" "$rc" \
    "$(echo "$t1 - $t0" | bc -l)" "$f" >> "$TSV"
}

for tok in $LADDER; do
  model=${tok%:*}; p=${tok#*:}
  for seed in $SEEDS; do
    for arm in $(ordered_arms "$model" "$p" "$seed"); do
      run_cell 1 "$model" "$p" "$seed" "$arm"
    done
  done
done
for tok in $LADDER; do
  model=${tok%:*}; p=${tok#*:}
  for seed in $REPLAY_SEEDS; do
    for arm in $(ordered_arms "$model" "$p" "$seed"); do
      run_cell 2 "$model" "$p" "$seed" "$arm"
    done
  done
done
echo "done: $TSV"
