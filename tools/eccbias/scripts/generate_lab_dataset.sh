#!/usr/bin/env bash
# Generate the demonstration dataset: every implementation installed here, on the curves it supports,
# with an A/A replicate (tag run2) of each, plus the synthetic positive controls.
# Usage: scripts/generate_lab_dataset.sh <dataset root> [keys per source (default 1000)] [gpg keys (default 60)]
# Only distributions (dist.*.json + meta.json without files) are kept in Git; the key files stay local.
set -euo pipefail
root=${1:?dataset root}
n=${2:-1000}
ngpg=${3:-60}
log=$root/generate.log
mkdir -p "$root"
echo "start $(date -u +%FT%TZ) n=$n ngpg=$ngpg host=$(hostname)" | tee -a "$log"

gen() { # generator curve [extra args...]
  local g=$1 c=$2; shift 2
  for tag in run1 run2; do
    echo "== $g $c $tag $(date -u +%T)" | tee -a "$log"
    eccbias gen -g "$g" -c "$c" -n "$n" -o "$root" --tag "$tag" "$@" 2>&1 | tee -a "$log"
  done
}

# real implementations
for c in P-256 P-384 secp256k1 X25519 Ed25519; do gen openssl-genpkey $c; done
gen openssl-ecparam P-256
gen openssl-ecparam secp256k1
for c in P-256 P-384 secp256k1 X25519 Ed25519; do gen python-cryptography $c; done
gen python-ecdsa P-256
gen python-ecdsa secp256k1
gen python-ecdsa-rfc6979 P-256
gen pycryptodome P-256
gen pycryptodome-rfc6979 P-256
gen pycryptodome Ed25519
gen pynacl X25519
gen pynacl Ed25519
gen coincurve secp256k1
for c in P-256 P-384 X25519 Ed25519; do gen go $c; done

# libgcrypt via gpg is slow: fewer keys, one replicate pair
for c in P-256 Ed25519 X25519; do
  for tag in run1 run2; do
    echo "== gpg $c $tag $(date -u +%T)" | tee -a "$log"
    eccbias gen -g gpg -c "$c" -n "$ngpg" -o "$root" --tag "$tag" 2>&1 | tee -a "$log"
  done
done

# synthetic positive controls on P-256 (seeded; seed 1 and 2 are the A/A pair of the null arm)
eccbias gen -g synthetic -c P-256 -n "$n" -o "$root" -O variant=uniform+k_uniform -O seed=1 --tag seed1 | tee -a "$log"
eccbias gen -g synthetic -c P-256 -n "$n" -o "$root" -O variant=uniform+k_uniform -O seed=2 --tag seed2 | tee -a "$log"
for v in modred64+k_uniform topbit+k_uniform halfrange+k_uniform clamp+k_uniform lsbzero+k_uniform short+k_uniform \
         uniform+k_top8zero uniform+k_lsbzero uniform+k_rfc6979 uniform+k_highs; do
  eccbias gen -g synthetic -c P-256 -n "$n" -o "$root" -O variant=$v -O seed=1 --tag seed1 | tee -a "$log"
done
# modular-reduction bias is only visible on an order well below 2^W: toy order 0xA000...0001 (W = 256)
toy=a000000000000000000000000000000000000000000000000000000000000001
for v in uniform modred modred64; do
  eccbias gen -g synthetic -c toy -n "$n" -o "$root" -O variant=$v -O seed=1 -O order=$toy --tag seed1 --no-sign | tee -a "$log"
done
echo "end $(date -u +%FT%TZ)" | tee -a "$log"
