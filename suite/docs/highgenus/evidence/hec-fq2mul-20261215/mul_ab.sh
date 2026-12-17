#!/usr/bin/env bash
# Paired A/B for the specialised k=2 product (--fast-fq-mul) over F_{p^2}, frozen by PREREG.md
# (study hec-fq2mul-20261215). --fast-places is ON in every arm: it is the merged baseline.
#   d2_m<0|1>    hec run --relations decomposition --decomp-fold --decomp-fb-alpha 0.75 --large-primes 2 --restart-comb 8 --fast-places [--fast-fq-mul]
#   walk_m<0|1>  hec run --relations walk --restart-comb 8 --fast-places [--fast-fq-mul]        (P <= WALK_MAX_P)
#   rhop         hec rho --rho-predict-only --fast-places                                      (matched rho cost model)
# The instance flags are identical for every arm of a (P, seed) cell; the curve/order/N/target are drawn in
# prepare and the flag changes no draw (gate E0'). Every run is single threaded (RAYON_NUM_THREADS=1).
# Because wall time is the ONLY metric this lever can move, EVERY measured seed is run twice (pass 2 is the
# A/A control that the verdict is read against).
# Pilot:    SIZES="101 163" SEEDS=1463638704 REPLAY_SEEDS= bash mul_ab.sh OUT/pilot
# Measured: bash mul_ab.sh OUT/measured
# Restart safety: a cell already recorded with exit 0 is skipped on a rerun; host.log gets one line per cell.
# [pcc:unverified] within-engine A/B on a shared cloud container.
set -u
cd "$(git rev-parse --show-toplevel)/suite" || exit 2
BIN=${BIN:-target/release/ca-ic}
OUT=${1:?usage: mul_ab.sh OUTDIR}
STUDY=${STUDY:-hec-fq2mul-20261215}
MASTER=${MASTER:-0x6a2b345e2e492aa8}
SIZES=${SIZES:-"101 163 197"}
SEEDS=${SEEDS:-"1176289754 2168167822 3652630401"}
# Every measured seed is replayed (A/A control). No colon: an explicitly empty value = no replay.
REPLAY_SEEDS=${REPLAY_SEEDS-"1176289754 2168167822 3652630401"}
COMB=${COMB:-8}
ARMS=${ARMS:-"d2_m0 d2_m1 walk_m0 walk_m1 rhop"}
WALK_MAX_P=${WALK_MAX_P:-163}
CELL_TIMEOUT=${CELL_TIMEOUT:-1800}
export RAYON_NUM_THREADS=1
mkdir -p "$OUT"
TSV="$OUT/runs.tsv"
[ -s "$TSV" ] || printf 'pass\tP\tseed\tarm\texit\twall_s\tjson\n' > "$TSV"

arm_flags() {
  local fm=""
  [ "${1##*_m}" = 1 ] && fm="--fast-fq-mul"
  case "$1" in
    d2_m*)   echo "hec run --relations decomposition --decomp-fold --decomp-fb-alpha 0.75 --large-primes 2 --restart-comb $COMB --fast-places $fm" ;;
    walk_m*) echo "hec run --relations walk --restart-comb $COMB --fast-places $fm" ;;
    rhop)    echo "hec rho --rho-predict-only --fast-places" ;;
    *) echo "unknown arm $1" >&2; return 1 ;;
  esac
}

cell_arms() {
  local P=$1 a
  for a in $ARMS; do
    case "$a" in walk_m*) [ "$P" -gt "$WALK_MAX_P" ] && continue ;; esac
    echo "$a"
  done
}

ordered_arms() { # stable hash order for one (P, seed) cell
  local P=$1 seed=$2 a
  cell_arms "$P" | while read -r a; do
    printf '%s %s\n' "$(printf '%s' "$STUDY/order/v1|$MASTER|$P|$seed|$a" | sha256sum | cut -c1-16)" "$a"
  done | sort | cut -d' ' -f2
}

host_line() {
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

for pass in 1 2; do
  [ "$pass" = 2 ] && SEEDS_THIS="$REPLAY_SEEDS" || SEEDS_THIS="$SEEDS"
  for P in $SIZES; do
    for seed in $SEEDS_THIS; do
      for arm in $(ordered_arms "$P" "$seed"); do
        run_cell "$pass" "$P" "$seed" "$arm"
      done
    done
  done
done
echo "done: $TSV"
