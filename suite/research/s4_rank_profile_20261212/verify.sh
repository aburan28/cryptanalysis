#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
sha256sum --quiet -c sources.sha256
(cd baseline && sha256sum --quiet -c basis.sha256)
sed -n '/^use std::collections/,/^use gb::{/p' baseline/standalone.rs | cmp - field.rs
flags=(--edition 2021 -O -Dwarnings -C overflow-checks=yes)
rustc "${flags[@]}" --test main.rs -o "$tmp/tests"
"$tmp/tests"
rustc "${flags[@]}" main.rs -o "$tmp/panel"
"$tmp/panel" > "$tmp/results.tsv" 2> "$tmp/stages.tsv" || { tail -15 "$tmp/stages.tsv" >&2; exit 1; }
case "${1:-}" in
    --record)
        test ! -e results.tsv && test ! -e stages.tsv || { echo 'Results already exist.' >&2; exit 2; }
        cp "$tmp/results.tsv" "$tmp/stages.tsv" . ;;
    ""|--record-hybrid)
        cmp "$tmp/results.tsv" results.tsv
        cmp "$tmp/stages.tsv" stages.tsv ;;
    *) echo 'Usage: ./verify.sh [--record | --record-hybrid]' >&2; exit 2 ;;
esac
if [[ ${1:-} != --record ]]; then
    "$tmp/panel" --hybrid > "$tmp/hybrid.tsv" 2> "$tmp/hybrid-stages.tsv" || { tail -15 "$tmp/hybrid-stages.tsv" >&2; exit 1; }
    if [[ ${1:-} == --record-hybrid ]]; then
        test ! -e hybrid.tsv && test ! -e hybrid-stages.tsv || { echo 'Hybrid results already exist.' >&2; exit 2; }
        cp "$tmp/hybrid.tsv" "$tmp/hybrid-stages.tsv" .
    else
        cmp "$tmp/hybrid.tsv" hybrid.tsv
        cmp "$tmp/hybrid-stages.tsv" hybrid-stages.tsv
    fi
fi
echo "All basis snapshots, baseline counts and coefficient identities matched."
