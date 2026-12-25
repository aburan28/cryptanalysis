#!/usr/bin/env bash
# Paired A/B for the order-14 folded genus-3 point decomposition, frozen by PREREG.md.
# Arms, per (nb, seed):
#   walk               hec run --relations walk                        (the engine's baseline)
#   arm2f_a<A>_L<L>    hec run --relations decomposition --decomp-fb-alpha A --large-primes L --decomp-fold
#                      (the merged +- fold, order 2)
#   arm2f14_a<A>_L<L>  the same with --decomp-fold14                   (order 14: (x,y) -> (zeta7 x, -y))
#   rhop               hec rho --rho-predict-only                      (rho cost model, negation map)
#   rhopa              hec rho --rho-predict-only --rho-automorphism   (the same model with the order-7 x-scaling
#                                                                       automorphism: / sqrt 7 more, + 7 applications per step)
#   rho                hec rho                                         (measured negation-map walk; secondary, nb <= RHO_MAX_NB)
#   rhoa               hec rho --rho-automorphism                      (measured walk on the 14 classes; secondary, nb <= RHO_MAX_NB)
# Instances are identical across arms for a given (nb, seed): the instance flags are the same and the arm flags
# only change the relation source. Arm order inside a (nb, seed) cell is a stable hash order (study, master seed,
# nb, seed, arm): reproducible, counterbalanced over the grid, never dependent on outcomes.
# Every run is single threaded, linear algebra included (RAYON_NUM_THREADS=1 is exported below); the previous
# study's relation collection was single threaded but its sparse linear algebra used every core (its Amendment 2).
# This script runs the binary and keeps the raw JSON. It computes nothing about the result: summarising and the
# decision rules are in decomp_fold14_summary.py.
# Two ways to name the (nb, arm) pairs of a run:
#   NBS x ARMS            every arm at every nb (used for the pilot)
#   PLAN=file             lines "nb<TAB>arm" (written by `decomp_fold14_summary.py pilot`)
# Restart safety: a finished cell (exit 0 recorded in runs.tsv) is skipped on a rerun; host.log gets one line per cell.
# [pcc:unverified] within-engine A/B on a shared cloud container.
set -u
cd "$(git rev-parse --show-toplevel)/suite" || exit 2
BIN=${BIN:-target/release/ca-ic}
OUT=${1:?usage: decomp_fold14_ab.sh OUTDIR}
STUDY=${STUDY:-hec-decomp-fold14-20261207}
MASTER=${MASTER:-0x405b7aa8ba647aa3}
NBS=${NBS:-"40 42 44 46 48 50 52"}
# Measured panel: sha256("$STUDY/seed/v1|$MASTER|measured|i")[:4], i = 1..3 (4..6 are the replacements of PREREG).
# The pilot overrides SEEDS with the pilot seed (role "pilot", i = 1) and REPLAY_SEEDS="".
SEEDS=${SEEDS:-"3698599408 386856133 1747962035"}
# Seeds whose cells are run a second time (replay and A/A noise control).
REPLAY_SEEDS=${REPLAY_SEEDS-"3698599408"}   # no colon: an explicitly empty value means no replay pass
ARMS=${ARMS:-"walk arm2f_a0.65_L2 arm2f_a0.70_L2 arm2f_a0.75_L2 arm2f_a0.80_L2 arm2f_a0.85_L2 arm2f14_a0.65_L2 arm2f14_a0.70_L2 arm2f14_a0.75_L2 arm2f14_a0.80_L2 arm2f14_a0.85_L2 arm2f14_a0.90_L2 rhop rhopa rho rhoa"}
PLAN=${PLAN:-}
WALK_MAX_NB=${WALK_MAX_NB:-48}             # the walk is not run beyond this nb (budget: its single-thread run passes the timeout)
RHO_MAX_NB=${RHO_MAX_NB:-48}               # the measured negation-map walk (rho) is not run beyond this nb (budget)
RHOA_MAX_NB=${RHOA_MAX_NB:-52}             # the measured 14-class walk (rhoa) is not run beyond this nb
REPLAY_NO_RHO_FROM=${REPLAY_NO_RHO_FROM:-46}     # the replay pass skips rho and rhoa at nb >= this
REPLAY_NO_WALK_FROM=${REPLAY_NO_WALK_FROM:-46}   # the replay pass skips the walk at nb >= this
CELL_TIMEOUT=${CELL_TIMEOUT:-1800}
export RAYON_NUM_THREADS=1
mkdir -p "$OUT"
TSV="$OUT/runs.tsv"
[ -s "$TSV" ] || printf 'pass\tnb\tseed\tarm\texit\twall_s\tjson\n' > "$TSV"

arm_flags() {
  case "$1" in
    walk) echo "hec run --relations walk" ;;
    arm2f14_a*_L*)
      a=${1#arm2f14_a}; a=${a%%_L*}; l=${1##*_L}
      echo "hec run --relations decomposition --decomp-fold14 --decomp-fb-alpha $a --large-primes $l" ;;
    arm2f_a*_L*)
      a=${1#arm2f_a}; a=${a%%_L*}; l=${1##*_L}
      echo "hec run --relations decomposition --decomp-fold --decomp-fb-alpha $a --large-primes $l" ;;
    rhop) echo "hec rho --rho-predict-only" ;;
    rhopa) echo "hec rho --rho-predict-only --rho-automorphism" ;;
    rho) echo "hec rho" ;;
    rhoa) echo "hec rho --rho-automorphism" ;;
    *) echo "unknown arm $1" >&2; return 1 ;;
  esac
}

cell_arms() { # arms of one nb, in plan or grid order, with the walk budget rule applied
  local nb=$1 a
  if [ -n "$PLAN" ]; then
    awk -F'\t' -v nb="$nb" '$1 == nb { print $2 }' "$PLAN"
  else
    for a in $ARMS; do echo "$a"; done
  fi | while read -r a; do
    if [ "$a" = walk ] && [ "$nb" -gt "$WALK_MAX_NB" ]; then continue; fi
    if [ "$a" = rho ] && [ "$nb" -gt "$RHO_MAX_NB" ]; then continue; fi
    if [ "$a" = rhoa ] && [ "$nb" -gt "$RHOA_MAX_NB" ]; then continue; fi
    echo "$a"
  done
}

ordered_arms() { # stable hash order for one (nb, seed) cell
  local nb=$1 seed=$2 a
  cell_arms "$nb" | while read -r a; do
    printf '%s %s\n' "$(printf '%s' "$STUDY/order/v1|$MASTER|$nb|$seed|$a" | sha256sum | cut -c1-16)" "$a"
  done | sort | cut -d' ' -f2
}

host_line() { # one line per cell in host.log: time, CPU model, cores, load (the host must not change inside a study stage)
  printf '%s\t%s\t%s\t%s\n' "$(date -u +%FT%TZ)" "$(grep -m1 'model name' /proc/cpuinfo | cut -d: -f2- | sed 's/^ *//')" \
    "$(nproc)" "$(cut -d' ' -f1-3 /proc/loadavg)" >> "$OUT/host.log"
}

run_cell() { # pass nb seed arm
  local pass=$1 nb=$2 seed=$3 arm=$4
  local f="$OUT/hec_${nb}_${seed}_${arm}_p${pass}.json"
  # Resume after a container restart: a (pass, nb, seed, arm) already recorded with exit 0 is not run again.
  # A cell that was running when the container died has no row (the row is written after the run) and is run whole.
  if awk -F'\t' -v p="$pass" -v n="$nb" -v s="$seed" -v a="$arm" '$1==p && $2==n && $3==s && $4==a && $5==0 {f=1} END {exit !f}' "$TSV"; then
    return 0
  fi
  host_line
  local sub; sub=$(arm_flags "$arm") || return 1
  local t0 t1 rc
  t0=$(date +%s.%N)
  # Same instance flags for every arm; --no-fold (the Jacobian-class fold of the walk engine, inert for the
  # decomposition arms) and a single walk thread are part of the frozen protocol (the gate checks
  # walk_threads == 1). The folds under test are the arm flags --decomp-fold and --decomp-fold14.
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
      if [ "$arm" = walk ] && [ "$nb" -ge "$REPLAY_NO_WALK_FROM" ]; then continue; fi
      if { [ "$arm" = rho ] || [ "$arm" = rhoa ]; } && [ "$nb" -ge "$REPLAY_NO_RHO_FROM" ]; then continue; fi
      run_cell 2 "$nb" "$seed" "$arm"
    done
  done
done
echo "done: $TSV"
