#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
(cd ../../.. && sha256sum -c suite/research/multiset_localized_20261214/parent.sha256)
tmp=$(mktemp -d)
trap 'find "$tmp" -depth -delete' EXIT
build=(exp build --)
compute=(exp compute --)
if [[ ${GITHUB_ACTIONS:-} == true ]];then build=(); compute=(); fi
"${build[@]}" rustc --edition 2021 -O -C overflow-checks=yes local.rs -o "$tmp/local"
"${compute[@]}" "$tmp/local" >"$tmp/local.jsonl"
(cd "$tmp"; sha256sum local.jsonl)
"${compute[@]}" python3 -B emit.py "$tmp"
(cd "$tmp"; sha256sum rules.json)
