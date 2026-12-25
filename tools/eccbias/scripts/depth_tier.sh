#!/usr/bin/env bash
# Depth tier: N keys per source for every implementation installed here, two replicates each
# (A/A pair), synthetic controls at the same N, gpg at N/10. Distributions only (scale mode).
# Usage: scripts/depth_tier.sh <output root> <N (default 100000)> [jobs (default cores)]
set -euo pipefail
root=${1:?output root}
n=${2:-100000}
jobs=${3:-$(nproc)}
ngpg=$((n / 10))
mkdir -p "$root"
log=$root/tier.log
common=(--dist-only --jobs "$jobs" --shard-size 5000 --sample 5000 --verify-every 20)
echo "start $(date -u +%FT%TZ) n=$n ngpg=$ngpg jobs=$jobs host=$(hostname) commit=$(git -C "$(dirname "$0")" rev-parse --short HEAD)" | tee -a "$log"

gen() { # generator curve tag [extra...]
  local g=$1 c=$2 t=$3; shift 3
  echo "== $g $c $t $(date -u +%T)" | tee -a "$log"
  eccbias gen -g "$g" -c "$c" -n "$n" -o "$root" --tag "$t" "${common[@]}" "$@" 2>&1 | tail -1 | tee -a "$log"
}

for tag in run1 run2; do
  for c in P-256 secp256k1 P-384 X25519 Ed25519; do gen python-cryptography $c $tag; done
  gen python-ecdsa P-256 $tag
  gen python-ecdsa secp256k1 $tag
  gen python-ecdsa-rfc6979 P-256 $tag
  gen pycryptodome P-256 $tag
  gen pycryptodome-rfc6979 P-256 $tag
  gen pycryptodome Ed25519 $tag
  gen pynacl X25519 $tag
  gen pynacl Ed25519 $tag
  gen coincurve secp256k1 $tag
  for c in P-256 P-384 X25519 Ed25519; do gen go $c $tag; done
  for c in P-256 secp256k1 P-384 X25519 Ed25519; do gen openssl-genpkey $c $tag; done
  gen openssl-ecparam P-256 $tag
done

# synthetic controls at the same N (seeds 1 and 2 of the null arm are its A/A pair)
syn() { echo "== synthetic $1 seed$2 $(date -u +%T)" | tee -a "$log"
  eccbias gen -g synthetic -c P-256 -n "$n" -o "$root" -O variant="$1" -O seed="$2" --tag "seed$2" "${common[@]}" 2>&1 | tail -1 | tee -a "$log"; }
syn uniform+k_uniform 1
syn uniform+k_uniform 2
for v in modred64+k_uniform topbit+k_uniform halfrange+k_uniform clamp+k_uniform lsbzero+k_uniform short+k_uniform \
         uniform+k_top8zero uniform+k_lsbzero uniform+k_rfc6979 uniform+k_highs; do syn "$v" 1; done
toy=a000000000000000000000000000000000000000000000000000000000000001
for v in uniform modred modred64; do
  echo "== synthetic toy $v $(date -u +%T)" | tee -a "$log"
  eccbias gen -g synthetic -c toy -n "$n" -o "$root" -O variant=$v -O seed=1 -O order=$toy --tag seed1 --no-sign "${common[@]}" 2>&1 | tail -1 | tee -a "$log"
done

# gpg: a process per key, N/10
for tag in run1 run2; do
  for c in P-256 Ed25519 X25519; do
    echo "== gpg $c $tag $(date -u +%T)" | tee -a "$log"
    eccbias gen -g gpg -c "$c" -n "$ngpg" -o "$root" --tag "$tag" --dist-only --jobs "$jobs" --shard-size 500 --sample 1000 --verify-every 20 2>&1 | tail -1 | tee -a "$log"
  done
done
echo "end $(date -u +%FT%TZ)" | tee -a "$log"
