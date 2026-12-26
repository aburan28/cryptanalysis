#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
build=()
if command -v exp >/dev/null; then build=(exp build --); fi
"${build[@]}" rustc --test --edition 2021 -C opt-level=2 -C overflow-checks=yes -C codegen-units=1 -Dwarnings gap.rs -o "$tmp/tests"
"${build[@]}" "$tmp/tests" --test-threads=1
