#!/usr/bin/env bash
set -euo pipefail
DIR="$(cd "$(dirname "$0")" && pwd)"
BIN="$DIR/../native/target/release/m5-molien-slope"
if [ ! -x "$BIN" ]; then
  export PATH="$HOME/.rustup/toolchains/1.98.0-x86_64-unknown-linux-gnu/bin:$PATH"
  (cd "$DIR/../native" && cargo build --release --quiet)
fi
exec "$BIN" --otto-arm "$1"
