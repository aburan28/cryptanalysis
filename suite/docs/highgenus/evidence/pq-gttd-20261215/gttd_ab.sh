#!/usr/bin/env bash
# Paired A/B for the reduced-base double-large-prime (Diem / GTTD) plane-quartic line path.
# Frozen by PREREG.md (study pq-gttd-20261215) with Amendments 1-3.
#
# Arms, per (P, seed); the instance (curve + planted target) is identical for every arm of a cell (same --field, --seed):
#   base   hec run --model plane-quartic --field P --seed S --order-from auto --force --fb-cap 500000   (full rational-point base; the baseline of record)
#   dlp    base + --fb-limit round(0.5*places) --large-primes 2      (ALPHA = 0.5, frozen; the pre-registered treatment)
#   dlp1   base + --fb-limit round(0.5*places) --large-primes 1      (one large prime, to separate the two halves)
#   dlpg   base + --fb-limit round(P^(2/3))   --large-primes 2      (Amendment 3: the method at its own p^(1-1/g) sizing, g = 3)
#   rhop   hec rho ... --rho-predict-only                            (matched rho cost model; no walk)
#   rho    hec rho ...                                              (matched rho, measured walk on the same planted target)
#
# No engine code is built or changed by this study (Amendment 2): --fb-limit and --large-primes already ship, so gate G0 is
# VACUOUS, not passed. `places` is read from `hec inspect` (plan_places_by_degree[1]) so the frozen hash arm order is kept
# intact; gttd_summary.py cross-checks it against the base arm's factor_base.size_before_limit and FAILS the cell on a mismatch.
#
# Seeds are NOT the flat manifest: Amendment 1 replaced it with the pinned-nb search, so SEEDS per rung come from pin_seeds.tsv
# (produced by the frozen search, stream label "pq-gttd-20261215/seed/v1|0x5968a5a9d200330e|pinned|<p>|<i>|<k>", first k whose
# realized nb is in [30, 33], cap k < 256).
#
# Arm order inside a cell is the stable hash order of (study, master, P, seed, arm): reproducible, never dependent on outcomes.
# Every run is single threaded (RAYON_NUM_THREADS=1). This script runs the binary and keeps the raw JSON; it computes nothing
# about the result: summarising and the decision rules are in gttd_summary.py.
#
# Pilot (harness check, no tunable):  PILOT=1 bash gttd_ab.sh OUT/pilot
# Measured:  bash gttd_ab.sh OUT/measured
# Restart safety: a finished cell (exit 0 recorded in runs.tsv) is skipped on a rerun; host.log gets one line per cell.
# [pcc:unverified] within-engine A/B on a shared cloud container.
set -u
cd "$(git rev-parse --show-toplevel)/suite" || exit 2
BIN=${BIN:-target/release/ca-ic}
OUT=${1:?usage: gttd_ab.sh OUTDIR}
STUDY=${STUDY:-pq-gttd-20261215}
MASTER=${MASTER:-0x5968a5a9d200330e}
ALPHA=${ALPHA:-0.5}
PS=${PS:-"2003 8009 20011 40009"}
PINS=${PINS:-docs/highgenus/evidence/pq-gttd-20261215/pin_seeds.tsv}
ARMS=${ARMS:-"base dlp dlp1 dlpg rhop rho"}
FBCAP=${FBCAP:-500000}
CELL_TIMEOUT=${CELL_TIMEOUT:-1800}
export RAYON_NUM_THREADS=1
mkdir -p "$OUT"
TSV="$OUT/runs.tsv"
[ -s "$TSV" ] || printf 'pass\tP\tseed\tarm\tfb_limit\texit\twall_s\tjson\n' > "$TSV"

# Seeds for rung $1: replicate order i = 1,2,3 from the pinned search (pass 1); the i = 1 cell is replayed as pass 2 (A/A).
seeds_for() { awk -F'\t' -v p="$1" '$1==p && $4=="hit" {print $3}' "$PINS"; }
places_for() { awk -F'\t' -v p="$1" -v s="$2" '$1==p && $3==s {print $5}' "$PINS"; }

# round(ALPHA * places) and round(P^(1-1/g)), g = 3. Closed forms; neither depends on any outcome.
n_dlp()  { python3 -c "import sys;print(max(1,round(float(sys.argv[1])*int(sys.argv[2]))))" "$ALPHA" "$1"; }
n_dlpg() { python3 -c "import sys;print(max(1,round(int(sys.argv[1])**(2.0/3.0))))" "$1"; }

arm_flags() { # the subcommand + flags for one arm, given P, seed and the cell's two reduced-base sizes
  local arm=$1 p=$2 s=$3 nd=$4 ng=$5
  local inst="--model plane-quartic --field $p --seed $s --order-from auto --force --fb-cap $FBCAP --max-seconds 3600"
  case "$arm" in
    base) echo "run $inst" ;;
    dlp)  echo "run $inst --fb-limit $nd --large-primes 2" ;;
    dlp1) echo "run $inst --fb-limit $nd --large-primes 1" ;;
    dlpg) echo "run $inst --fb-limit $ng --large-primes 2" ;;
    rhop) echo "rho $inst --rho-predict-only" ;;
    rho)  echo "rho $inst" ;;
    *) echo "unknown arm $arm" >&2; return 1 ;;
  esac
}

arm_fblimit() { case "$1" in dlp|dlp1) echo "$2" ;; dlpg) echo "$3" ;; *) echo 0 ;; esac; }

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

run_cell() { # pass P seed arm n_dlp n_dlpg
  local pass=$1 p=$2 seed=$3 arm=$4 nd=$5 ng=$6
  local f="$OUT/gttd_${p}_${seed}_${arm}_p${pass}.json"
  if awk -F'\t' -v p="$pass" -v n="$p" -v s="$seed" -v a="$arm" '$1==p && $2==n && $3==s && $4==a && $6==0 {f=1} END {exit !f}' "$TSV"; then
    return 0
  fi
  host_line
  local sub; sub=$(arm_flags "$arm" "$p" "$seed" "$nd" "$ng") || return 1
  local t0 t1 rc
  t0=$(date +%s.%N)
  timeout "$CELL_TIMEOUT" "$BIN" hec $sub --json 2>"$f.err" >"$f"
  rc=$?
  t1=$(date +%s.%N)
  printf '%s\t%s\t%s\t%s\t%s\t%s\t%.3f\t%s\n' "$pass" "$p" "$seed" "$arm" "$(arm_fblimit "$arm" "$nd" "$ng")" "$rc" \
    "$(echo "$t1 - $t0" | bc -l)" "$f" >> "$TSV"
}

run_pass() { # pass, then the seeds to use for each rung
  local pass=$1 only_first=$2 p seed nd ng places n
  for p in $PS; do
    ng=$(n_dlpg "$p")
    n=0
    for seed in $(seeds_for "$p"); do
      n=$((n + 1))
      [ "$only_first" = 1 ] && [ "$n" -gt 1 ] && break
      places=$(places_for "$p" "$seed")
      [ -n "$places" ] || { echo "no places for $p/$seed in $PINS" >&2; continue; }
      nd=$(n_dlp "$places")
      for arm in $(ordered_arms "$p" "$seed"); do
        run_cell "$pass" "$p" "$seed" "$arm" "$nd" "$ng"
      done
    done
  done
}

run_pass 1 0
run_pass 2 1   # replay of the first pinned cell per rung: the A/A timing control
echo "done: $TSV"
