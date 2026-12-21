#!/usr/bin/env bash
set -euo pipefail
export PATH="$HOME/.rustup/toolchains/1.98.0-x86_64-unknown-linux-gnu/bin:$PATH"
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
BIN="$SCRIPT_DIR/../native/target/release/zs4-pade-nodes"
if [ -x "$BIN" ]; then
  exec "$BIN" --otto
else
  exec cargo run --quiet --release --manifest-path "$SCRIPT_DIR/../native/Cargo.toml" -- --otto
fi
