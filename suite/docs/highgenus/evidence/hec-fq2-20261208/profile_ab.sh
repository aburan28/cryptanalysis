#!/usr/bin/env bash
# Paired A/B for the fast degree-1 factor-base enumeration (--fast-places) over the extension base field F_{p^2},
# frozen by PREREG.md (study hec-fq2-20261208). Arms, per (P, seed); every decomposition/walk arm carries the merged
# comb (--restart-comb 8), and fb1 adds --fast-places:
#   d2_fb<0|1>   hec run --relations decomposition --decomp-fold --decomp-fb-alpha 0.75 --large-primes 2 --restart-comb 8 [--fast-places]
#   walk_fb<0|1> hec run --relations walk --restart-comb 8 [--fast-places]                          (P <= WALK_MAX_P)
#   rhop         hec rho --rho-predict-only                                                          (matched rho cost model, negation map)
# The instance flags (--source random --field P^2 --seed SEED ...) are identical for every arm of a (P, seed) cell;
# the curve/order/N/target are drawn in prepare, before --fast-places takes effect, so both arms share them. Every run
# is single threaded (RAYON_NUM_THREADS=1). This script runs the binary and keeps the raw JSON; summarising and the
# decision rules are in profile_summary.py.
# Pilot (harness check on the pilot seed, no tunable):   SIZES="101 163" SEEDS=691202852 REPLAY_SEEDS= bash profile_ab.sh OUT/pilot
# Measured:   bash profile_ab.sh OUT/measured
# Restart safety: a finished cell (exit 0 recorded in runs.tsv) is skipped on a rerun; host.log gets one line per cell.
# [pcc:unverified] within-engine A/B on a shared cloud container.
set -u
cd "$(git rev-parse --show-toplevel)/suite" || exit 2
BIN=${BIN:-target/release/ca-ic}
OUT=${1:?usage: profile_ab.sh OUTDIR}
STUDY=${STUDY:-hec-fq2-20261208}
MASTER=${MASTER:-0x410abd0eb28c5650}
SIZES=${SIZES:-"101 163 251"}
# Measured panel: sha256("$STUDY/seed/v1|$MASTER|measured|i")[:4], i = 1..3 (4..6 are the replacements of PREREG).
SEEDS=${SEEDS:-"562978288 2456364950 728974102"}
# Seeds whose cells are run a second time (replay and A/A noise control). No colon: an explicitly empty value = no replay.
REPLAY_SEEDS=${REPLAY_SEEDS-"562978288"}
COMB=${COMB:-8}
ARMS=${ARMS:-"d2_fb0 d2_fb1 walk_fb0 walk_fb1 rhop"}
WALK_MAX_P=${WALK_MAX_P:-163}
CELL_TIMEOUT=${CELL_TIMEOUT:-1800}
export RAYON_NUM_THREADS=1
mkdir -p "$OUT"
TSV="$OUT/runs.tsv"
[ -s "$TSV" ] || printf 'pass\tP\tseed\tarm\texit\twall_s\tjson\n' > "$TSV"

arm_flags() {
  local fp=""
  [ "${1##*_fb}" = 1 ] && fp="--fast-places"
  case "$1" in
    d2_fb*)   echo "hec run --relations decomposition --decomp-fold --decomp-fb-alpha 0.75 --large-primes 2 --restart-comb $COMB $fp" ;;
    walk_fb*) echo "hec run --relations walk --restart-comb $COMB $fp" ;;
    rhop)     echo "hec rho --rho-predict-only" ;;
    *) echo "unknown arm $1" >&2; return 1 ;;
  esac
}

cell_arms() { # arms of one P, with the walk budget rule applied
  local P=$1 a
  for a in $ARMS; do
    case "$a" in walk_fb*) [ "$P" -gt "$WALK_MAX_P" ] && continue ;; esac
    echo "$a"
  done
}

ordered_arms() { # stable hash order for one (P, seed) cell
  local P=$1 seed=$2 a
  cell_arms "$P" | while read -r a; do
    printf '%s %s\n' "$(printf '%s' "$STUDY/order/v1|$MASTER|$P|$seed|$a" | sha256sum | cut -c1-16)" "$a"
  done | sort | cut -d' ' -f2
}

host_line() { # one line per cell in host.log
  printf '%s\t%s\t%s\t%s\n' "$(date -u +%FT%TZ)" "$(grep -m1 'model name' /proc/cpuinfo | cut -d: -f2- | sed 's/^ *//')" \
    "$(nproc)" "$(cut -d' ' -f1-3 /proc/loadavg)" >> "$OUT/host.log"
}

run_cell() { # pass P seed arm
  local pass=$1 P=$2 seed=$3 arm=$4
  local f="$OUT/hec_${P}_${seed}_${arm}_p${pass}.json"
  if awk -F'\t' -v p="$pass" -v n="$P" -v s="$seed" -v a="$arm" '$1==p && $2==n && $3==s && $4==a && $5==0 {f=1} END {exit !f}' "$TSV"; then
    return 0
  fi
  host_line
  local sub; sub=$(arm_flags "$arm") || return 1
  local t0 t1 rc
  t0=$(date +%s.%N)
  timeout "$CELL_TIMEOUT" "$BIN" $sub --model hyperelliptic --genus 3 --source random --field "${P}^2" \
    --seed "$seed" --no-fold --fb-cap 400000 --force --max-seconds 3600 --json 2>"$f.err" >"$f"
  rc=$?
  t1=$(date +%s.%N)
  printf '%s\t%s\t%s\t%s\t%s\t%.3f\t%s\n' "$pass" "$P" "$seed" "$arm" "$rc" \
    "$(echo "$t1 - $t0" | bc -l)" "$f" >> "$TSV"
}

for P in $SIZES; do
  for seed in $SEEDS; do
    for arm in $(ordered_arms "$P" "$seed"); do
      run_cell 1 "$P" "$seed" "$arm"
    done
  done
done
for P in $SIZES; do
  for seed in $REPLAY_SEEDS; do
    for arm in $(ordered_arms "$P" "$seed"); do
      run_cell 2 "$P" "$seed" "$arm"
    done
  done
done
echo "done: $TSV"
