#!/usr/bin/env bash
set -euo pipefail
DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
BIN="$DIR/../native/target/release/m4-cubic-pencil-nogo"
if [ ! -x "$BIN" ]; then
  export PATH="$HOME/.rustup/toolchains/1.98.0-x86_64-unknown-linux-gnu/bin:$PATH"
  cargo build --release --manifest-path "$DIR/../native/Cargo.toml" --quiet
fi
exec "$BIN" --otto
