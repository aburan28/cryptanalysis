#!/usr/bin/env bash
set -euo pipefail
BIN="../native/target/release/m2-serre-tate-audit"
if [ ! -x "$BIN" ]; then
  export PATH="$HOME/.rustup/toolchains/1.98.0-x86_64-unknown-linux-gnu/bin:$PATH"
  (cd ../native && cargo build --release --quiet)
fi
exec "$BIN" --otto-arm "$OTTO_ARM" --otto-seed "$OTTO_SEED" --otto-metrics "$OTTO_METRICS"
