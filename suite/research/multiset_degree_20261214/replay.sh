#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
parent=../multiset_actions_20261214
(cd ../../.. && sha256sum -c suite/research/multiset_degree_20261214/parent.sha256)
tmp=$(mktemp -d)
trap 'find "$tmp" -depth -delete' EXIT
build=(exp build --)
compute=(exp compute --)
if [[ ${GITHUB_ACTIONS:-} == true ]];then build=(); compute=(); fi
"${build[@]}" rustc --edition 2021 -O -C overflow-checks=yes "$parent/export.rs" -o "$tmp/export"
"${compute[@]}" "$tmp/export" >"$tmp/actions.jsonl"
"${compute[@]}" python3 -B "$parent/actions.py" <"$tmp/actions.jsonl" >"$tmp/tables.jsonl"
(cd "$tmp";sha256sum actions.jsonl tables.jsonl) | diff -u "$parent/outputs.sha256" -
"${compute[@]}" python3 -B search.py "$tmp/actions.jsonl" "$tmp"
(cd "$tmp";sha256sum formulas.json tables.json work.json) | tee "$tmp/digest"
cat "$tmp/formulas.json" "$tmp/work.json"
