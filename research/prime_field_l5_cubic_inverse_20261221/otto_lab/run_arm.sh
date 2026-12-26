#!/bin/sh
set -eu
export PATH="$HOME/.rustup/toolchains/1.98.0-x86_64-unknown-linux-gnu/bin:$PATH"
BIN="../native/target/release/l5-cubic-inverse"
if [ ! -x "$BIN" ]; then
  cargo build --release --quiet --manifest-path ../native/Cargo.toml
fi
exec "$BIN" --otto-arm "$1"
