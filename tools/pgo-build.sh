#!/usr/bin/env bash
# tools/pgo-build.sh — the PGO build recipe for the measured ca-icx binary
# (IC increment 67, ECC2K-130 chain).
#
# Usage: pgo-build.sh <output> [workdir]
#   <output>   path for the PGO binary
#   [workdir]  profile working directory (default /var/tmp/opencode/pgo)
#
# The chain's measured binaries are built with profile-guided optimization:
# ≈15 min the first time (the instrumented build), ≈3 min after (cached).
# Measured on 2026-12-23 (3 interleaved pairs, `instructions:u`):
# degree 23 −3.4% (−1.42M, twice-independent collections), degree 13
# −5.7…−6.6%.  The PGO binary is output-identical, ALL-native-counter-
# identical and `s`-bit-identical to the plain build — run the A/B gate
# before trusting it (see the increment-67 session-log entry).
#
# The profile is toolchain-specific (rustc 1.100 / LLVM 23 raw format 11):
# regenerate after any toolchain update, and note that `exp build` does not
# pass RUSTFLAGS/CARGO_TARGET_DIR through, so this script drives cargo
# directly.  llvm-profdata comes from the toolchain's `llvm-tools`
# component (the system LLVM may expect an older raw format).
set -euo pipefail

OUT="${1:?usage: pgo-build.sh <output> [workdir]}"
WORK="${2:-/var/tmp/opencode/pgo}"
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
SUITE="$ROOT/suite"
# Pin the working directory to the repo root before any cargo build.  The
# v0-mangling crate hash of an instrumented (-Cprofile-generate) build tracks
# cargo's cwd: run from the repo root it is the hash the recorded profile was
# collected under (this toolchain: sjMzU9Rfk8fk); run from the package dir or
# anywhere else it is a different hash (seU0q0c2qDgK), and -Cprofile-use then
# silently matches nothing — the "PGO" build is a plain build plus flag
# overhead (~2M instructions deg-23) with no error.  --manifest-path does not
# neutralise this.  Both arms are built from this one cwd, so pinning it makes
# the recipe independent of where the script is invoked from (tick 209/210).
cd "$ROOT"

export PATH="$HOME/.cargo/bin:$HOME/.rustup/toolchains/stable-x86_64-unknown-linux-gnu/bin:$PATH"
RUSTUP="${RUSTUP:-$HOME/.cargo/bin/rustup}"
PROFDATA_BIN="$HOME/.rustup/toolchains/stable-x86_64-unknown-linux-gnu/lib/rustlib/x86_64-unknown-linux-gnu/bin/llvm-profdata"
if [ ! -x "$PROFDATA_BIN" ]; then
    "$RUSTUP" component add llvm-tools --toolchain stable
fi

mkdir -p "$WORK"

# 1. Instrumented build (cached: skipped when the binary is present).
GEN="$WORK/target-pgo-gen/release/ca-icx"
if [ ! -x "$GEN" ]; then
    echo ">> instrumented build (~10 min, one time)..."
    CARGO_TARGET_DIR="$WORK/target-pgo-gen" \
    RUSTFLAGS="-Cprofile-generate=$WORK/pgo-prof" \
    cargo build --release --bin ca-icx --manifest-path "$SUITE/Cargo.toml"
fi

# 2. Profile collection on the chain's benchmark runs.  The runtime's
# default raw-profile name is shared, so each run would overwrite the
# last; %p keeps one file per process.  Degree 23 runs last: the larger
# run dominates the profile.
rm -rf "$WORK/pgo-prof" && mkdir -p "$WORK/pgo-prof"
for i in 1 2 3; do
    LLVM_PROFILE_FILE="$WORK/pgo-prof/run-%p.profraw" \
        "$GEN" run ecc2-131 --degree 13 --max-trials 20000 --rho-runs 0 >/dev/null 2>&1
done
for i in 1 2 3; do
    LLVM_PROFILE_FILE="$WORK/pgo-prof/run-%p.profraw" \
        "$GEN" run ecc2-131 --degree 23 --max-trials 20000 --rho-runs 0 >/dev/null 2>&1
done

# 3. Merge.
"$PROFDATA_BIN" merge -output="$WORK/pgo.profdata" "$WORK"/pgo-prof/*.profraw

# 4. PGO build.
echo ">> PGO build (~2 min)..."
CARGO_TARGET_DIR="$WORK/target-pgo-use" \
RUSTFLAGS="-Cprofile-use=$WORK/pgo.profdata -Cllvm-args=-pgo-warn-missing-function" \
cargo build --release --bin ca-icx --manifest-path "$SUITE/Cargo.toml"
cp "$WORK/target-pgo-use/release/ca-icx" "$OUT"
echo ">> PGO binary: $OUT"
echo ">> gate before use: A/B against the chain-head binary — outputs, ALL"
echo ">> native counters, recovered logs identical; s bit-identical."
