#!/usr/bin/env bash
# Paired A/B for the fixed-base comb of the relation-walk restarts, frozen by PREREG.md (study hec-restart-20261207).
# Arms, per (nb, seed); k is the comb window (0 = off, the engine as merged):
#   f14_w<k>   hec run --relations decomposition --decomp-fold14 --decomp-fb-alpha 0.75 --large-primes 2 --restart-comb k
#   f2_w<k>    hec run --relations decomposition --decomp-fold   --decomp-fb-alpha 0.75 --large-primes 2 --restart-comb k
#   walk_w<k>  hec run --relations walk --restart-comb k                         (nb <= WALK_MAX_NB)
#   rhop       hec rho --rho-predict-only                                        (rho cost model, negation map)
#   rhopa      hec rho --rho-predict-only --rho-automorphism                     (the model with the order-7 x-scaling automorphism)
# The instance flags are identical for every arm of a (nb, seed) cell. Arm order inside a cell is the stable hash order of
# (study, master seed, nb, seed, arm): reproducible, never dependent on outcomes. Every run is single threaded, linear algebra
# included (RAYON_NUM_THREADS=1 is exported below). This script runs the binary and keeps the raw JSON; it computes nothing about the
# result: summarising and the decision rules are in restart_comb_summary.py.
# Pilot (window choice):   ARMS="f14_w0 f14_w2 f14_w3 f14_w4 f14_w5 f14_w6 f14_w8" NBS="40 48 52" SEEDS=964465301 REPLAY_SEEDS= \
#                            bash restart_comb_ab.sh OUT/pilot
# Measured (W from the pilot):   W=<w> bash restart_comb_ab.sh OUT/measured
# Restart safety: a finished cell (exit 0 recorded in runs.tsv) is skipped on a rerun; host.log gets one line per cell.
# [pcc:unverified] within-engine A/B on a shared cloud container.
set -u
cd "$(git rev-parse --show-toplevel)/suite" || exit 2
BIN=${BIN:-target/release/ca-ic}
OUT=${1:?usage: restart_comb_ab.sh OUTDIR}
STUDY=${STUDY:-hec-restart-20261207}
MASTER=${MASTER:-0xd968d16d50670682}
NBS=${NBS:-"40 44 48 52"}
# Measured panel: sha256("$STUDY/seed/v1|$MASTER|measured|i")[:4], i = 1..3 (4..6 are the replacements of PREREG).
SEEDS=${SEEDS:-"1481574727 3853519789 2939532753"}
# Seeds whose cells are run a second time (replay and A/A noise control).
REPLAY_SEEDS=${REPLAY_SEEDS-"1481574727"}   # no colon: an explicitly empty value means no replay pass
W=${W:-}
if [ -z "${ARMS:-}" ]; then
  [ -n "$W" ] || { echo "set W (the pilot's window) or ARMS" >&2; exit 2; }
  ARMS="f14_w0 f14_w$W f2_w0 f2_w$W walk_w0 walk_w$W rhop rhopa"
fi
WALK_MAX_NB=${WALK_MAX_NB:-44}
CELL_TIMEOUT=${CELL_TIMEOUT:-1800}
export RAYON_NUM_THREADS=1
mkdir -p "$OUT"
TSV="$OUT/runs.tsv"
[ -s "$TSV" ] || printf 'pass\tnb\tseed\tarm\texit\twall_s\tjson\n' > "$TSV"

arm_flags() {
  local k=${1##*_w}
  case "$1" in
    f14_w*)  echo "hec run --relations decomposition --decomp-fold14 --decomp-fb-alpha 0.75 --large-primes 2 --restart-comb $k" ;;
    f2_w*)   echo "hec run --relations decomposition --decomp-fold --decomp-fb-alpha 0.75 --large-primes 2 --restart-comb $k" ;;
    walk_w*) echo "hec run --relations walk --restart-comb $k" ;;
    rhop)    echo "hec rho --rho-predict-only" ;;
    rhopa)   echo "hec rho --rho-predict-only --rho-automorphism" ;;
    *) echo "unknown arm $1" >&2; return 1 ;;
  esac
}

cell_arms() { # arms of one nb, with the walk budget rule applied
  local nb=$1 a
  for a in $ARMS; do echo "$a"; done | while read -r a; do
    case "$a" in walk_w*) [ "$nb" -gt "$WALK_MAX_NB" ] && continue ;; esac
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
  if awk -F'\t' -v p="$pass" -v n="$nb" -v s="$seed" -v a="$arm" '$1==p && $2==n && $3==s && $4==a && $5==0 {f=1} END {exit !f}' "$TSV"; then
    return 0
  fi
  host_line
  local sub; sub=$(arm_flags "$arm") || return 1
  local t0 t1 rc
  t0=$(date +%s.%N)
  # Same instance flags for every arm; --no-fold (the Jacobian-class fold of the walk engine, inert for the decomposition
  # arms) and a single walk thread are part of the frozen protocol (the gate checks walk_threads == 1).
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
